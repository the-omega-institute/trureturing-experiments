"""在已认证的 72152 个正零点中寻找靠近连续双读数伙伴的有编号背景。"""
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb, acb, ctx

ROOT = Path(__file__).resolve().parent
fiber = run_path(str(ROOT/"ch39-two-readout-fiber.py"))
shell = fiber["shell"]
TARGET = 12182
DIGEST = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"


def indexed_angles(n,codes):
    midpoint=arb(codes[n-1])/2**80
    t=acb.zeta_zero(n).imag
    assert abs(t-midpoint)<arb(1)/2**81
    out=[]
    for rate in (shell["a"],shell["b"]):
        phase=rate*t
        revolution=(phase/(2*arb.pi())).floor().unique_fmpz()
        assert revolution is not None
        out.append(phase-2*revolution*arb.pi())
    return t,out


def readouts(angles):
    phases={k:acb(0,x).exp() for k,x in zip((724,804),angles)}
    matrix=shell["matrix"](0,phases)
    det=matrix.det()
    inverse=matrix.inv()
    assert det.imag.contains(0) and det.real>0
    pivots=[]
    for i in (0,1):
        q=inverse[i,i]
        assert q.imag.contains(0) and q.real>0
        pivots.append(1/q.real)
    return (det.real.log()-shell["logdet"](0,{}),*pivots)


def candidates(codes,target,partner):
    heights=np.array([n/2**80 for n in codes])
    angles=heights[:,None]*np.array([float(shell[k]) for k in ("a","b")])
    torus_distance=np.max(abs((angles-np.array([float(z.mid()) for z in partner])+np.pi)%(2*np.pi)-np.pi),axis=1)
    ids=np.flatnonzero(torus_distance<.35)
    base=np.array(shell["matrix"](0,{}).tolist(),dtype=complex)
    reference= np.linalg.slogdet(base)[1]
    ranks=[]
    for start in range(0,len(ids),128):
        chunk=ids[start:start+128]
        matrices=np.tile(base,(len(chunk),1,1))
        for i,j,d,_ in shell["edges"]:
            if d in (724,804):
                column=0 if d==724 else 1
                matrices[:,i,j]*=np.exp(1j*angles[chunk,column])
                matrices[:,j,i]=matrices[:,i,j].conj()
        D=np.linalg.slogdet(matrices)[1]-reference
        p=1/np.linalg.inv(matrices)[:,0,0].real
        distances=np.maximum(abs(D-float(target[0].mid())),abs(p-float(target[1].mid())))
        ranks.extend((float(e),int(i+1)) for i,e in zip(chunk,distances))
    ranks.sort()
    return ranks


def verify():
    ctx.prec=288
    data=(ROOT/"ch39-prime-two-zero-heights.u96be").read_bytes()
    assert sha256(data).hexdigest()==DIGEST and len(data)==72152*12
    codes=[int.from_bytes(data[i:i+12],"big") for i in range(0,len(data),12)]
    t,angles=indexed_angles(TARGET,codes)
    target=readouts(angles)
    partner,_,_=fiber["other_phase"](fiber["readouts"](*angles))
    ranks=candidates(codes,target,partner)
    print("相位邻域候选数与首列",len(ranks),ranks[:5],flush=True)
    h,f,j,_=fiber["matter"](angles)
    assert h!=f and j.is_zero()
    _,n=ranks[0]
    assert n==53255
    t,angles=indexed_angles(n,codes)
    values=readouts(angles)
    gaps=[v-w for v,w in zip(values,target)]
    rho=abs(gaps[0]).max(abs(gaps[1]))
    h,f,j,separation=fiber["matter"](angles)
    assert h==f==(6,5,7,8) and j>arb(".9636125162")
    assert arb(".00011459966918")<rho<arb(".00011459966919")
    assert gaps[2]<-arb(".0076745631")
    assert rho/2<arb(".00005730") and j/2>arb(".48180625")
    print("编号、高度、相位",n,t.str(20),[x.str(18) for x in angles])
    print("两端读数",[v.str(18) for v in target],[v.str(18) for v in values])
    print("三读数的有符号差",[v.str(18) for v in gaps])
    print("两读数无穷距离、汤川强度、确定性误差下限",rho.str(20),j.str(20),(j/2).str(20))
    print("两种格动量、全格间隔",h,f,[v.str(10) for v in separation])
    return n,gaps,rho,j


if __name__=="__main__":
    verify()
