"""Closed amplitude-band exclusion with outward interval rows and exact integer dual tests."""
import argparse
from functools import lru_cache
from pathlib import Path
import json
from time import monotonic
import numpy as np
import highspy
def highs(rows, lower_rows, upper_rows, lower_columns, upper_columns):
    solver=highspy.Highs()
    solver.setOptionValue("output_flag",False)
    solver.setOptionValue("threads",1)
    solver.addVars(len(lower_columns),np.asarray(lower_columns),np.asarray(upper_columns))
    matrix=np.asarray(rows)
    indices,cols=np.nonzero(matrix)
    start=np.searchsorted(indices,np.arange(len(matrix)+1)).astype(np.int32)
    solver.addRows(len(matrix),np.asarray(lower_rows),np.asarray(upper_rows),len(cols),start,
                   cols.astype(np.int32),matrix[indices,cols])
    return solver

parser=argparse.ArgumentParser()
parser.add_argument('which'); parser.add_argument('left',type=float);parser.add_argument('right',type=float)
parser.add_argument('limit',type=int);parser.add_argument('--name',default='band')
args=parser.parse_args()
prefix=Path(f'{args.name}-{args.which}-{args.left}-{args.right}')
left=np.nextafter(args.left,-np.inf); right=np.nextafter(args.right,np.inf)
ratio=np.nextafter(left/right,-np.inf)
K=70
def down(x):return np.nextafter(x,-np.inf)
def up(x):return np.nextafter(x,np.inf)
def sh(x):return x,x
def add(a,b):return down(a[0]+b[0]),up(a[1]+b[1])
def neg(a):return -a[1],-a[0]
def mul(a,b):
    vals=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]]
    return down(np.minimum.reduce(vals)),up(np.maximum.reduce(vals))
def inv(a):
    assert np.all(a[0]>0)
    return down(1/a[1]),up(1/a[0])
def middle(a):return (a[0]+a[1])/2
def ivdata(x):return x[...,0],x[...,1]
def stack(*items):return tuple(np.vstack(v) for v in zip(*items))
def at(mat,i):return mat[0][i],mat[1][i]
data=np.load(f'band-{args.which}-data.npz')
F=ivdata(data['faces']); S=ivdata(data['sines']); soft=data['soft'];dr=data['dr'];ns=data['n']
R=len(ns);T=len(F[0]);P=T//R-1
H=add(sh(1.),mul(sh(right),F))
raw=stack(S,add(at(F,slice(R,None)),neg(tuple(np.tile(a[:R],(P,1)) for a in F))))
features=stack(H,raw)
mat=middle(features)
fs=data['support']; vl,vu=ivdata(data['vertices'])
indices=np.arange(len(fs))
basefeat=sh(np.zeros((len(fs),len(mat))))
for i in range(3):
    val=(features[0][:,fs[:,i]].T,features[1][:,fs[:,i]].T)
    basefeat=add(basefeat,mul((vl[:,i,None],vu[:,i,None]),val))
zerofeat=at(tuple(v.T for v in features),0)
vtx=tuple(np.vstack((a,b)) for a,b in zip(basefeat,add(mul(sh(ratio),basefeat),mul(add(sh(1.),sh(-ratio)),zerofeat))))
V=middle(vtx)
low,high=vtx[0].min(0),vtx[1].max(0)
width=high-low
var=V.var(0)
@lru_cache(None)
def affine(k):
    f=V[:,k]
    cov=((f-f.mean())[:,None]*(V-V.mean(0))).mean(axis=0)
    slope=cov/(var[k]+1e-20); scale=np.sqrt(var/(var[k]+1e-20))
    slopes=slope+np.array([-3.,-1.5,-.5,0,.5,1.5,3.])[:,None]*scale[None,:]
    lb=[];ub=[]
    for sl in slopes:
        off=add(vtx,neg(mul(sh(sl),(vtx[0][:,k,None],vtx[1][:,k,None]))))
        lb.append(off[0].min(0));ub.append(off[1].max(0))
    return slopes,np.array(lb),np.array(ub)
def tighten(L,U,k,a,b):
    sl,lb,ub=affine(k);pro=mul(sh(sl),(a,b))
    lo=np.maximum(L,down(lb+pro[0]).max(0));hi=np.minimum(U,up(ub+pro[1]).min(0))
    lo[k]=max(lo[k],a);hi[k]=min(hi[k],b)
    return lo,hi

dim=K+T
# Explicit auxiliary bounds follow from |S p|<=69, |raw difference|<=2 and H>=min(H).
minH=low[:T].min()
assert minH>0, 'This replay needs positive uniform face bounds in the requested amplitude panel.'
gmax=int(np.ceil(100/minH)); gapmax=int(np.ceil(3/minH))
lbcol=np.r_[np.zeros(K),np.full(R,-gmax),np.full(T-R,-gapmax)].astype(np.int64)
ubcol=np.r_[np.ones(K),np.full(R,gmax),np.full(T-R,gapmax)].astype(np.int64)
SCALE=2**36
def quant(row,b):
    # Binary upper coefficients for the nonnegative simplex coordinates, nearest for auxiliaries.
    # The interval coefficient at a signed auxiliary can be chosen at either endpoint at cost
    # width * max|aux|. Each outward-to-integer conversion is corrected below.
    a=row[1].copy()
    rr=np.ceil(a*SCALE).astype(np.int64)
    # Inputs that are exact zero contribute no loss. Converting binary64 to a 2^-36 grid is exact
    # for the stated coefficient bound, up to the at-most-one-grid-unit directed rounding below.
    assert abs(a).max()<1e5
    active=(row[0][K:]!=0)|(row[1][K:]!=0)
    rad=up(row[1][K:]-row[0][K:]) if np.any(active) else 0
    if np.any(active):
        extra=up((rad[active]+1/SCALE)*ubcol[K:][active])
        b=down(b-up(float(np.sum(extra))*(1+1e-12)+1e-25))
    return rr,int(np.floor(b*SCALE))
def form(v,extra=()):
    l=np.zeros(dim);u=l.copy();l[:K],u[:K]=v
    for j,(a,b) in extra:l[j]=a;u[j]=b
    return l,u
zero=sh(np.zeros(K));base=[]
def impose_into(dst,vec,b=0.,extra=()):
    dst.append(quant(form(vec,extra),b))
for sidx in soft:
    row=at(S,sidx)
    impose_into(base,row);impose_into(base,neg(row))
impose_into(base,sh(np.ones(K)),1);impose_into(base,sh(-np.ones(K)),-1)
for i in range(2):
    a=[(K+j,sh(float(ns[j]*dr[j,i]))) for j in range(R) if dr[j,i]]
    impose_into(base,zero,extra=a);impose_into(base,zero,extra=[(j,neg(t)) for j,t in a])
for j in soft:
    impose_into(base,zero,extra=[(K+j,sh(1.))]);impose_into(base,zero,extra=[(K+j,sh(-1.))])
for m in range(P):
    impose_into(base,zero,extra=[(K+R+m*R+i,sh(-float(ns[i]))) for i in range(R)])
l0=np.zeros(K);l0[0]=-1
impose_into(base,sh(l0),-up(1-ratio))
def rows_vector(L,U,br):
    parts=[np.stack([a for a,_ in base])]
    rhs=[np.array([b for _,b in base],dtype=np.int64)]
    def emit(vec,b,idx=None,coeff=None):
        a=np.atleast_2d(vec[1]);m=len(a)
        mat0=np.zeros((m,dim),dtype=np.int64)
        mat0[:,:K]=np.ceil(a*SCALE).astype(np.int64)
        b=np.broadcast_to(b,(m,)).astype(float)
        if idx is not None:
            idx=np.asarray(idx,dtype=int)
            coeff=np.broadcast_to(coeff,(m,))
            mat0[np.arange(m),idx]=np.ceil(coeff*SCALE).astype(np.int64)
            b=down(b-up((1/SCALE)*ubcol[idx]*(1+1e-12)+1e-25))
        parts.append(mat0);rhs.append(np.floor(b*SCALE).astype(np.int64))
    def mult_rows(v,a):return mul((v[0][:,None],v[1][:,None]),a)
    zvec=sh(np.zeros((R,K)))
    if br:
        idx,lo,hi=zip(*br);vec=at(features,np.array(idx))
        emit(vec,np.asarray(lo));emit(neg(vec),-np.asarray(hi))
    a,b=L[:R],U[:R]
    gl,gu=mul((L[T:T+R],U[T:T+R]),inv((a,b)))
    F0=at(H,slice(R));N0=at(raw,slice(R));ii=K+np.arange(R)
    for den,val,sgn in [(a,gl,1),(b,gu,1),(a,gu,-1),(b,gl,-1)]:
        vv=add(N0,neg(mult_rows(sh(val),F0)))
        if sgn<0:vv=neg(vv)
        bd=mul(sh(val),sh(den))
        emit(vv,(-bd[1] if sgn>0 else bd[0]),ii,-sgn*den)
    emit(zvec,gl,ii,1.);emit(zvec,-gu,ii,-1.)
    j=np.arange(R,T);i=j%R
    left=np.minimum(L[i],L[j]);right0=np.maximum(U[i],U[j])
    lo=inv(sh(left));hi=inv(sh(right0))
    sec=neg(mul(lo,hi));ins=add(lo,hi)
    bar=inv(add(sh(left),sh(right0)))
    tan=mul(sh(-4.),mul(bar,bar));intan=mul(sh(4.),bar)
    hh=mul(sh(.5),add(at(H,i),at(H,j)));nn=at(raw,j)
    for ff,g in [(hi[0],L[T+j]),(lo[1],U[T+j])]:
        sl=tuple(np.where(g>=0,t,z) for t,z in zip(tan,sec))
        ic=tuple(np.where(g>=0,t,z) for t,z in zip(intan,ins))
        vv=neg(add(mult_rows(sh(ff),nn),mult_rows(mul(sh(g),sl),hh)))
        bb=add(mul(sh(g),ic),neg(mul(sh(ff),sh(g))))[0]
        emit(vv,bb,K+j,1.)
    rr,bb=np.vstack(parts),np.concatenate(rhs)
    assert np.max(np.abs(rr))<1e5*SCALE
    return rr,bb
def checkduals(rr,bb,y):
    if not np.isfinite(y).all() or y.max()<=0:return None
    y=np.maximum(y,0)/y.max()
    for bits in [20,30,40]:
        yy=np.rint(y*2**bits).astype(np.int64);idx=np.flatnonzero(yy)
        sy=yy[idx].astype(object)
        coef=sy@rr[idx].astype(object);rhs=sy@bb[idx].astype(object)
        mx=sum(v*int(u if v>=0 else l) for v,l,u in zip(coef,lbcol,ubcol))
        dif=rhs-mx
        if dif>0:return float(dif/(SCALE*sum(sy)))
    return None
def test(L,U,br):
    if np.any(L>U):return None,'bound',None
    rr,bb=rows_vector(L,U,br)
    h=highs(rr/SCALE,bb/SCALE,np.full(len(bb),np.inf),lbcol,ubcol)
    h.run();st=h.getModelStatus()
    if st==highspy.HighsModelStatus.kInfeasible:
        _,ok,dual=h.getDualRay()
        if ok:
            good=checkduals(rr,bb,dual)
            if good:return None,'dual',good
    if st!=highspy.HighsModelStatus.kOptimal:
        # A numerically weak status does not close a branch.
        k=int(np.argmax(np.where(np.arange(len(width))<R,(U-L)/(width+1e-14),0)))
        return k,'subdivide',None
    v=np.array(h.getSolution().col_value);w=v[:K]
    hh=mat[:T]@w;g=mat[T:]@w; ge=v[K:K+R]-g[:R]/hh[:R]
    bared=dr.T@(ns*g[:R]/hh[:R]);realgap=np.log(hh[R:].reshape((-1,R))/hh[:R])@ns
    remaining=(U-L)/(width+1e-14);score=np.zeros(len(L))
    if max(realgap)*4>=max(abs(bared)):
        m=realgap.argmax();jj=R*(m+1)+np.arange(R)
        d=np.maximum((np.log(hh[jj]/hh[:R])/right-v[K+jj])*ns,0)
        score[:R]=d*(U[:R]-L[:R])/hh[:R];score[jj]=d*(U[jj]-L[jj])/hh[jj]
        score[T+jj]=d*remaining[T+jj]*.3
    else:
        i=abs(bared).argmax();d=np.maximum(0,-np.sign(bared[i])*ge*ns*dr[:,i])
        score[:R]=d*(U[:R]-L[:R])/hh[:R];score[T:T+R]=d*remaining[T:T+R]*.25
    score[remaining<.015]=0
    if score.max()<1.e-10:score=np.where(np.arange(len(width))<R,remaining,0)
    return int(score.argmax()),'feasible',None
if __name__=='__main__':
    import pickle
    log=prefix.with_suffix(prefix.suffix+'.state')
    stack=[(low,high,[],0)];tested=closed=bd=fail=md=0;small=1.
    if log.exists():
        with log.open('rb') as ff:stack,tested,closed,bd,fail,md,small=pickle.load(ff)
    start=monotonic()
    def save():
        temp=Path(str(log)+'.tmp')
        with temp.open('wb') as f:pickle.dump((stack,tested,closed,bd,fail,md,small),f)
        temp.replace(log)
    while stack and tested<args.limit:
        L,U,br,d=stack.pop();k,how,gap=test(L,U,br);tested+=1;md=max(md,d)
        if k is None:
            closed+=1;bd+=int(how=='bound')
            if gap:small=min(small,gap)
        else:
            fail+=int(how=='subdivide')
            m=(L[k]+U[k])/2
            if d>80 or not L[k]<m<U[k]:raise RuntimeError(('unresolved',d,k))
            for a,b in [(L[k],m),(m,U[k])]:
                ll,uu=tighten(L,U,k,a,b);stack.append((ll,uu,br+[(k,a,b)],d+1))
        if tested%100==0:
            print(tested,closed,bd,fail,len(stack),md,small,round(monotonic()-start,1),flush=True);save()
    save();print('final',tested,closed,bd,fail,len(stack),md,small,round(monotonic()-start,1),flush=True)
