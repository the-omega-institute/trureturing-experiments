"""十三格联合角导数。邻站 Schur 补、随机消元次序和整体色旋转。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb

original = run_path(str(Path(__file__).with_name("ch39-joint-torque-site-integral.py")))
links = original["links"]
volume = original["volume"]
b,delta = arb(11)/20,arb(9)/2000


def check_neighbors():
    axes = [tuple(int(i==j) for i in range(4)) for j in range(4)]
    axes.append((-1,-1,-1,-1))
    neighbors = {tuple(sign*v % 13 for v in axis) for axis in axes for sign in (-1,1)}
    assert len(neighbors)==10
    for p in neighbors:
        for q in neighbors:
            assert tuple((a-b)%13 for a,b in zip(p,q)) not in neighbors


def tilted_spectrum():
    u,v,vc,w,wc = links["coefficients"](39)
    c = links["local"]["axis"]
    dv,dw = [[-x/(2*c) for x in row] for row in (vc,wc)]
    angle = 2*arb.pi()/13
    trig = [(angle*i).sin_cos() for i in range(13)]
    y = 2*(angle-u[0].acos()).cos()+2*v[0]+w[0]-4
    e = -2*dw[0]
    d0 = 2*(y+4)-b*e+delta
    dtilt = arb(0)
    for k in product(range(13),repeat=4):
        i,j,l,m = k
        sn,cs = trig[(-sum(k))%13]
        s1,s2 = trig[i][0]-trig[l][0],trig[j][0]-trig[m][0]
        t = 2*(y+4-u[0]*(trig[i][1]+trig[l][1])-v[0]*(trig[j][1]+trig[m][1])-w[0]*cs)
        vec = [2*(u[h]*s1+v[h]*s2+w[h]*sn) for h in (1,2,3)]
        dvec = [2*(dv[h]*s2+dw[h]*sn) for h in (1,2,3)]
        tc = t-b*e*(1-cs)+delta
        cross = (vec[2],0,-vec[0])
        dvec = [a-v/4 for a,v in zip(dvec,cross)]
        zvec = [x+b*dx for x,dx in zip(vec,dvec)]
        db = tc*tc-sum(z*z for z in zvec)
        assert tc>0 and db>0
        dtilt += db.log()
    return y,e,d0,dtilt/volume

def verify():
    check_neighbors()
    y,e,d0,dt = tilted_spectrum()
    _,_,_,_,dm,tot,rad,v0 = original["spectral_data"]()
    shift,strength = original["shift"],original["strength"]
    cap = v0/2
    remainder = tot-3*cap
    assert 0<remainder<cap
    # 在四个实协方差本征值的和与上限已知时，平方和在三个取上限时最大。
    twice_square = 2*(3*cap*cap+remainder*remainder)
    offset = b*e-delta
    center = y-offset/2
    const = y*offset-offset*offset/4
    print("两种比较核、局域迹与径向协方差",*[x.str(12) for x in (dt,dm,tot,rad,v0)],flush=True)
    worst = arb(1)
    step = 2
    for i in range(580,820,step):
        temp = (arb(i)/1000).union(arb(i+step)/1000)
        mean_log = arb(0)
        for k in range(11):
            d = d0-k/d0
            best = arb(0)
            for j in range(401):
                rr = arb(j)/200
                if j<400:
                    rr = rr.union(arb(j+1)/200)
                best = best.max(original["laplace_bound"](temp,rr,center,d,j==400))
            assert best < 1
            mean_log += best.log()/11
        assert y-temp*(tot+2*rad)>0
        # 平移均值取 y-T(tot+2rad)，已消去四次矩中的均值平方。
        g = shift*tot+(strength-4*y)*rad+temp*(4*rad*tot+4*rad**2-twice_square)
        score = arb(".0294555")+(const-temp*(dm-dt-g+mean_log))/b
        worst = worst.min(score)
    print("0.58≤T≤0.82 的联合角导数下界",worst.lower().str(12),flush=True)
    assert worst > arb(".00025")


if __name__ == "__main__":
    verify()
