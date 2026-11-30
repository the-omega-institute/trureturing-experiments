"""十三格联合角力的低温界。逐站积分四次势并在凝聚方向取各向异性高斯。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb

links = run_path(str(Path(__file__).with_name("ch39-five-link-gaussian-torque.py")))
volume = 13**4
b = arb(5)/12
delta = arb(1)/10000
shift = arb(1)/20
strength = 3


def spectral_data():
    u,v,vc,w,wc = links["coefficients"](39)
    c = links["local"]["axis"]
    dv,dw = [[-x/(2*c) for x in row] for row in (vc,wc)]
    angle = 2*arb.pi()/13
    trig = [(angle*i).sin_cos() for i in range(13)]
    y = 2*(angle-u[0].acos()).cos()+2*v[0]+w[0]-4
    e = -2*dw[0]
    d0 = 2*(y+4)-b*e+delta
    gram = {}
    dmass = dtilt = avg = arb(0)
    for k in product(range(13),repeat=4):
        i,j,l,m = k
        sn,cs = trig[(-sum(k))%13]
        s1,s2 = trig[i][0]-trig[l][0],trig[j][0]-trig[m][0]
        t = 2*(y+4-u[0]*(trig[i][1]+trig[l][1])-v[0]*(trig[j][1]+trig[m][1])-w[0]*cs)
        vec = [2*(u[h]*s1+v[h]*s2+w[h]*sn) for h in (1,2,3)]
        dvec = [2*(dv[h]*s2+dw[h]*sn) for h in (1,2,3)]
        tc = t-b*e*(1-cs)+delta
        zvec = [x+b*dx for x,dx in zip(vec,dvec)]
        db = tc*tc-sum(z*z for z in zvec)
        ts = t+shift
        ds = ts*ts-sum(x*x for x in vec)
        assert tc>0 and db>0 and ts>0 and ds>0, (k,tc,db,ts,ds,y,e)
        g = (ts-vec[2])/ds
        if k == (1,0,12,0):
            assert (t+vec[2]).contains(0) and vec[2]<0
            assert all(x.contains(0) for x in vec[:2])
        gram[k] = g,(2*ts*g-1)/ds
        dmass += ds.log()
        dtilt += db.log()
        avg += ts/ds
    v0 = avg/volume
    mass = dmass/volume
    rad = correction = arb(0)
    p = (1,0,-1,0)
    for k in gram:
        plus = gram[tuple((i+j)%13 for i,j in zip(p,k))]
        minus = gram[tuple((i-j)%13 for i,j in zip(p,k))]
        g,g2 = [(a+c)/2 for a,c in zip(plus,minus)]
        v = 1+strength*g
        mass += v.log()/(2*volume)
        rad += g/(2*v*volume)
        correction += strength*g2/(2*v*volume)
    return y,e,d0,dtilt/volume,mass,2*v0-correction,rad,v0


def laplace_bound(t,r,center,d0,unbounded):
    # q=Tw 只选试探值，之后的上界完全用含端点区间求值。
    q = ((center-r.mid()-2*t.mid()/d0)/(arb(1)/2+2*r.mid()/d0)).mid()
    h = 1-q/d0
    assert h>0 and (not unbounded or q<0)
    pref = (q*((r-center)+q*(center/d0+arb(1)/4)-q*q/(4*d0))/(t*h)).exp()/h**2
    if pref < arb(".82"):
        return pref
    alpha = 4*t/(d0*h)**2
    beta = 4*r/(d0*h**3)
    # 在各子段用 log(1+x)>=x/(1+x) 把特征函数模包在高斯下。
    integral = arb(4).erfc()
    for j in range(16):
        lo,hi = arb(j)/4,arb(j+1)/4
        slope = (1+(alpha+beta)/(1+alpha*hi**2)).sqrt().lower()
        integral += ((slope*hi).erf()-(slope*lo).erf())/slope
    return pref*integral


def verify():
    y,e,d0,dt,dm,tot,rad,v0 = spectral_data()
    offset = b*e-delta
    center = y-offset/2
    const = y*offset-offset*offset/4
    print("两种比较核、局域迹与径向协方差",*[x.str(12) for x in (dt,dm,tot,rad,v0)],flush=True)
    worst = arb(1)
    step = 2
    for i in range(80,580,step):
        temp = (arb(i)/1000).union(arb(i+step)/1000)
        best = arb(0)
        for j in range(401):
            r = arb(j)/200
            if j<400:
                r = r.union(arb(j+1)/200)
            best = best.max(laplace_bound(temp,r,center,d0,j==400))
        assert y-temp*(tot+2*rad)>0 and best<1
        # 平移均值取 y-T(tot+2rad)，已消去四次矩中的均值平方。
        g = shift*tot+(strength-4*y)*rad+temp*(4*rad*tot+4*rad**2-v0*tot)
        score = arb(".0294555")+(const-temp*(dm-dt-g+best.log()))/b
        worst = worst.min(score)
    print("0.08≤T≤0.58 的联合角导数下界",worst.lower().str(12),flush=True)
    assert worst > arb("0.00187799")


if __name__ == "__main__":
    verify()
