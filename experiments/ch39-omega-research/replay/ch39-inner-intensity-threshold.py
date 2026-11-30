"""第35枚参考上三内站共同四次作用的无量纲强度与绝对四点阈值。"""
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

model = run_path(str(Path(__file__).with_name("ch39-inner-radial-quartic-crossing.py")))
ward, block = model["ward"], model["block"]
dimension = model["dimension"]


def spectrum():
    rest = [i for i in range(19) if i not in (6,7,8)]
    inner = [6,7,8]
    shell = ward["shell"]
    height = acb.zeta_zero(35).imag
    coords = shell["sites"]
    r = shell["R"]
    def angle(d):
        return (1-arb(d)/(2*r)).acos()
    clocks = {d:angle(d)-angle(244) for d in (724,804)}
    phases = {d:acb(0,height*w).exp() for d,w in clocks.items()}
    poles = []
    for q, copies in zip(ward["charges"], ward["multiplicities"]):
        # 以当前精度重建老模型的边；原文件在载入时以192位缓存了边表。
        h = acb_mat(19,19)
        for i,site in enumerate(coords):
            v = sum(site)
            h[i,i] = 20000*(v-35)*(v-49)**2-6-arb(2)*(v-35)/7
        for i,j,d,_ in shell["edges"]:
            transport = shell["unit"](i,j)*(-1 if d==200 else 1)*phases.get(d,1)
            h[i,i] += 1
            h[j,j] += 1
            h[i,j] = -transport**q
            h[j,i] = h[i,j].conjugate()
        link = block(h,rest,inner)
        schur = block(h,inner,inner)-link.conjugate().transpose()*block(h,rest,rest).inv()*link
        for value in schur.eig(algorithm="rump"):
            assert value.imag.contains(0) and value.real > 0
            poles.append((value.real,copies))
    assert sum(d for _,d in poles) == dimension == 45
    return poles


def partial_fractions(poles):
    output = []
    for i,(a,d) in enumerate(poles):
        coeff = [arb(1)]+[arb(0)]*(d-1)
        for j,(b,m) in enumerate(poles):
            if i == j:
                continue
            gap = b-a
            assert not gap.contains(0)
            factor = [gap**(-m)]
            for k in range(1,d):
                factor.append(-factor[-1]*(m+k-1)/(k*gap))
            coeff = [sum(coeff[r]*factor[k-r] for r in range(k+1)) for k in range(d)]
        output.append((a,d,coeff))
    return output


def moments(data,lam,degree):
    result = [arb(0)]*(degree+1)
    for a,d,coeff in data:
        if lam.is_zero():
            integrals = [arb(factorial(k))/a**(k+1) for k in range(d+degree)]
        else:
            e = a*a/(4*lam)
            integrals = [arb.pi().sqrt()/(2*lam.sqrt())*e.exp()*e.sqrt().erfc()]
            integrals.append((1-a*integrals[0])/(2*lam))
            for k in range(2,d+degree):
                integrals.append(((k-1)*integrals[k-2]-a*integrals[k-1])/(2*lam))
        for k,c in enumerate(reversed(coeff)):
            for j in range(degree+1):
                result[j] += c*integrals[k+j]/factorial(k)
    assert result[0] > 0 and all(x>0 for x in result)
    return [v/result[0] for v in result]


def readings(m):
    mean,second,third,fourth = m[1:5]
    ratio = second/mean**2
    slope4 = second**2-fourth
    slope = slope4/mean**2+2*second*(third-mean*second)/mean**3
    return ratio,slope,slope4


def product(a, b, step):
    # 两个区间 Taylor 多项式相乘；所有超阶项归到最高次的区间系数。
    order = len(a)-1
    raw = [arb(0)]*(2*order+1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            raw[i+j] += x*y
    domain = arb(0).union(step)
    tail = raw[-1]
    for value in reversed(raw[order:-1]):
        tail = value+domain*tail
    return raw[:order]+[tail]


def evaluate(coefficients, step):
    domain = arb(0).union(step)
    total = coefficients[-1]
    for value in reversed(coefficients[:-1]):
        total = value+domain*total
    return total


def finite_derivative(m, step):
    order = (len(m)-5)//2
    rows = []
    for j in range(5):
        row = [(-1)**k*m[j+2*k]/factorial(k) for k in range(order)]
        bound = (m[j+2*order]/factorial(order)).upper()
        row.append(arb(0,bound))
        rows.append(row)
    z,a,b,c,d = rows
    bc,ad = product(b,c,step),product(a,d,step)
    left = product(z,[2*u-v for u,v in zip(bc,ad)],step)
    right = product(a,product(b,b,step),step)
    return evaluate([u-v for u,v in zip(left,right)],step)


def certify_finite(data):
    # 端点均为 2^-24 的整数倍，每个盒逐点覆盖而端点不受舍入影响。
    grid = 1 << 24
    end = 16384*grid
    index = count = 0
    while index < end:
        m = moments(data, arb(index)/grid, 16)
        width = min(end-index, (index+grid//64)//16)
        while not finite_derivative(m,arb(width)/grid) < 0:
            width //= 2
            assert width > 0
        index += width
        count += 1
    return count


def certify_strong():
    coeff,(bound,_,_),_ = model["moments"](35)
    n = model["order"]
    tmax = arb(1)/128
    radial = [((arb(dimension+k)/2).gamma()/(arb(dimension)/2).gamma())
              for k in range(n+4)]
    rows, slopes = [], []
    for j in range(3):
        raw = [(-1)**k*coeff[k][0]*radial[k+j]/radial[k] for k in range(n+1)]
        rem = (radial[n+1+j]*bound**(n+1)/factorial(n+1)).upper()
        rows.append(raw[:-1]+[raw[-1]+arb(0,(rem*tmax).upper())])
        slopes.append([k*raw[k] for k in range(1,n+1)]+[arb(0,((n+1)*rem).upper())])
    z,a,b = rows
    dz,da,db = slopes
    left = product(a,[x+y for x,y in zip(product(db,z,tmax),product(b,dz,tmax))],tmax)
    right = product(da,product(b,z,tmax),tmax)
    derivative = evaluate([x-2*y for x,y in zip(left,right)],tmax)
    return derivative, (radial[2]/radial[1]**2)


def verify():
    ctx.prec = 896
    data = partial_fractions(spectrum())
    count = certify_finite(data)
    strong, limit = certify_strong()
    print("有限耦合轴闭格数、强端 t 导数分子、极限",count,strong.str(14,more=True),limit.str(15),flush=True)
    assert arb(".11") < strong < arb(".42")
    endpoints = [arb(".078843280731781"), arb(".078843280731783")]
    mleft,mright = (moments(data,l,4) for l in endpoints)
    threshold = arb(46)/45
    left_ratio,right_ratio = (readings(m)[0] for m in (mleft,mright))
    assert left_ratio > threshold > right_ratio > limit
    moment = mleft[2].union(mright[2])
    mean = mleft[1].union(mright[1])
    assert arb("49.119999865116") < moment < arb("49.119999865117")
    assert arb("6.9319675259692") < mean < arb("6.9319675259694")
    print("两端 g2−46/45",(left_ratio-threshold).str(12),(right_ratio-threshold).str(12))
    print("临界绝对四点强度与二点强度",moment.str(16,more=True),mean.str(16,more=True))
    gaussian = moments(data,arb(0),4)
    print("高斯端 g2 和绝对四点强度",readings(gaussian)[0].str(14),gaussian[2].str(14))


if __name__ == "__main__":
    verify()
