"""十三格完整非负四次标量配分的有限温度角导数，由指数倾斜与积分界认证。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb

links = run_path(str(Path(__file__).with_name("ch39-five-link-gaussian-torque.py")))
SIZE = 13
VOLUME = SIZE**4
TILTS = (arb(5)/12, -arb(3)/8)


def spectral_data():
    u,v,vc,w,wc = links["coefficients"](39)
    cosine = links["local"]["axis"]
    dv,dw = [[-a/(2*cosine) for a in row] for row in (vc,wc)]
    delta = 2*arb.pi()/SIZE
    trig = [(k*delta).sin_cos() for k in range(SIZE)]
    top = 2*(delta-u[0].acos()).cos()+2*v[0]+w[0]
    y, e = top-4, -2*dw[0]
    special = {(1,0,12,0),(12,0,1,0)}
    log_mass = variance = arb(0)
    logs = [arb(0) for _ in TILTS]
    for momentum in product(range(SIZE),repeat=4):
        i,j,l,m = momentum
        sn, cs = trig[(-sum(momentum))%SIZE]
        a,b = trig[i][0]-trig[l][0],trig[j][0]-trig[m][0]
        scalar = 2*(top-u[0]*(trig[i][1]+trig[l][1])-v[0]*(trig[j][1]+trig[m][1])-w[0]*cs)
        slope = -e*(1-cs)
        vec = [2*(u[h]*a+v[h]*b+w[h]*sn) for h in (1,2,3)]
        dvec = [2*(dv[h]*b+dw[h]*sn) for h in (1,2,3)]
        det = (scalar+y)**2-sum(x*x for x in vec)
        assert scalar+y > 0 and det > 0
        log_mass += det.log()
        variance += (scalar+y)/det
        for index,tilt in enumerate(TILTS):
            a0 = scalar+tilt*slope
            if momentum in special:
                # 两个特殊动量各有一条精确零线，其余本征值为迹。
                assert slope.contains(0) and all(z.contains(0) for z in dvec)
                positive_det = 2*a0
            else:
                vector = [x+tilt*z for x,z in zip(vec,dvec)]
                positive_det = a0*a0-sum(x*x for x in vector)
            assert a0 > 0 and positive_det > 0
            logs[index] += positive_det.log()
    return y,e,log_mass/VOLUME,variance/VOLUME,[t/VOLUME for t in logs]


def bounds(data,temperature):
    y,e,log_mass,variance,logs = data
    assert y-3*temperature*variance > 0
    result = []
    for tilt,log_normal in zip(TILTS,logs):
        shifted = y-tilt*e/2
        assert shifted > 0
        root = (arb.pi()*VOLUME).sqrt()
        argument = VOLUME/(2*temperature)+VOLUME*shifted*root/temperature**(arb(3)/2)
        # τ log(argument) 在 (0,temperature] 单调；丢掉正的 3τ²v² 项给统一界。
        assert argument.log() > arb(3)/2 and log_mass-log_normal > 0
        loss = temperature*(log_mass-log_normal+argument.log()/VOLUME)
        bound = e*y-tilt*e**2/4-loss/tilt
        result.append(bound)
    return result


def verify():
    data = spectral_data()
    y,e,dm,v,logs = data
    print("基态模长平方、底谱导数、试探对数行列式与每分量协方差除以温度",
          *[value.str(13) for value in (y,e,dm,v)])
    print("两个倾斜核的正谱对数行列式每胞",*[value.str(13) for value in logs])
    for end,lo,hi in ((".001",".01031321",".01137988"), (".01",".00587102",".01626929"),
                      (".02",".00093668",".021701"), (".08","-.02866064",".054278")):
        low,high = bounds(data,arb(end))
        print("全温度段 0<τ≤",end,"完整标量角导数的下、上界",low.str(11),high.str(11))
        assert low > arb(lo) and high < arb(hi)
        if end == ".08":
            assert low+arb(".02945550") > arb(".0007948")


if __name__ == "__main__":
    verify()
