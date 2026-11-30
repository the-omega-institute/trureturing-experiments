"""固定归一四维欧氏动量球的体积测度后，六个匹配值同时局部稳定所需的最低势次数。"""
from math import comb, factorial, prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb

pair = run_path(str(Path(__file__).with_name("ch39-common-quadratic-vacuum.py")))
q = pair["q"]
cutoff = arb(1024)
order = 12
nodes = [arb.legendre_p_root(order,k,weight=True) for k in range(order)]


def radial_force_and_slope(parts):
    force, slope = arb(0),arb(0)
    for ref,cur,floor,trace_sum,scale,dim,b,db in parts:
        limit = cutoff/scale
        left = arb(0)
        integral = arb(0)
        while left < limit.mid():
            right = min(limit.mid(),(left+(floor+left)/2).mid())
            span = right-left
            half = span/2
            center = (left+right)/2
            panel = arb(0)
            for x,weight in nodes:
                u = center+half*x
                panel += weight*u*u*(cur(u)-ref(u))
            # 对 u²/(λ+u) 的 2n 阶导数使用完整正谱的零动量逆迹上界。
            error = trace_sum*span**(2*order+1)/(
                (floor+left)**(2*order-2)*(2*order+1)*comb(2*order,order)**2)
            integral += half*panel+arb(0,error.upper())
            left = right
        endpoint,_ = pair["narrow_pair"](ref,cur,floor,trace_sum,limit.lower(),limit.upper(),False)
        integral += (limit-limit.mid())*limit**2*endpoint
        weight = 4*dim/cutoff**2
        force += weight*b*scale**2*integral
        slope += weight*((db+4*b*b)*scale**2*integral-2*b*b*cutoff**3*endpoint/scale)
    return force,slope


def interpolated_curvatures(z, width, forces, slopes):
    assert all(a<b for a,b in zip(z,z[1:]))
    product_prime = [prod(x-y for j,y in enumerate(z) if i!=j) for i,x in enumerate(z)]
    base = []
    for i in range(len(z)):
        # 五次插值多项式在节点的导数，由重心权重计算。
        derivative = sum((forces[j]-forces[i])*product_prime[i]/((z[i]-y)*product_prime[j])
                         for j,y in enumerate(z) if i!=j)
        base.append(derivative/width-slopes[i])
    return product_prime,base


def squared_mass_coordinate(rows, forces, slopes):
    masses,readings,derivatives = [],[],[]
    for (w,_),force,slope in zip(rows,forces,slopes):
        d = (w-1)/(1+4*w)
        dp, dpp = 5/(1+4*w)**2,-40/(1+4*w)**3
        first,second = 2*d*dp,2*(dp**2+d*dpp)
        assert first>0
        masses.append(d*d)
        readings.append(force/first)
        derivatives.append((slope-force*second/first)/first**2)
    center = (masses[0]+masses[-1])/2
    width = (masses[-1]-masses[0])/2
    z = [(y-center)/width for y in masses]
    z[0],z[-1] = arb(-1),arb(1)
    product_prime,base = interpolated_curvatures(z,width,readings,derivatives)
    assert base[-1]<0
    correction = q(".00000665")
    curvatures = [v+correction*d/width for v,d in zip(base,product_prime)]
    for curvature in curvatures:
        assert curvature>q("2e-7"), curvature
    print("用右下型平方质量倍率为坐标，六次势的最右端曲率",base[-1].str(6),
          "七次势的最小曲率下界",min(c.lower() for c in curvatures).str(6),flush=True)


def mass_curve_coordinate(rows, forces, slopes):
    def log_slopes(w):
        return 5/(1+5*w),-5/(1-5*w),-1/(1-w)-4/(1+4*w)

    def speed(w, analytic):
        u,e,d = log_slopes(w)
        return (3*u*u+e*e+3*d*d).sqrt(analytic=analytic)

    positions,readings,derivatives = [],[],[]
    for (w,_),force,slope in zip(rows,forces,slopes):
        length = acb.integral(speed,q("-.45"),w.mid(),abs_tol=q("1e-25"),rel_tol=q("1e-25"))
        assert length.is_finite() and length.imag.contains(0)
        u,e,d = log_slopes(w)
        dprime = -1/(1-w)**2+16/(1+4*w)**2
        first = (3*u*u+e*e+3*d*d).sqrt()
        second = (-3*u**3-e**3+3*d*dprime)/first
        positions.append(length.real+(w-w.mid())*first)
        readings.append(force/first)
        derivatives.append((slope-force*second/first)/first**2)
    center = (positions[0]+positions[-1])/2
    width = (positions[-1]-positions[0])/2
    z = [(s-center)/width for s in positions]
    z[0],z[-1] = arb(-1),arb(1)
    product_prime,base = interpolated_curvatures(z,width,readings,derivatives)
    assert base[0]<0 and base[-1]<0
    for t,d,c in zip(z,product_prime,base):
        assert c+(q(".000009")+q(".000021")*t)*d/width > q(".00003")
    print("沿对数质量曲线的弧长坐标，六次势两端曲率均负，八次势六处曲率均大于 0.00003",flush=True)


def normalized_tangent_rows(rows, forces):
    # Cramer 行列式比值中约去未被替换的两行的分母，以及公共常数 120·5³。
    def numerator(x,y,z):
        return (x-y)*(x-z)*(y-z)*(25*x*y*z+7*(x*y+x*z+y*z)+x+y+z+1)

    def denominator(t):
        return (1-25*t*t)*(1-t)*(1+4*t)

    w = [row[0] for row in rows]
    assert all(a>0 for a in forces)
    indices = (0,2,5)
    basis = [w[i] for i in indices]
    det = numerator(*basis)
    coordinates = []
    for j in range(len(rows)):
        if j in indices:
            coordinates.append([arb(int(i==j)) for i in indices])
            continue
        row = []
        for k,i in enumerate(indices):
            nodes = basis.copy()
            nodes[k] = w[j]
            row.append(numerator(*nodes)/det*denominator(w[i])/denominator(w[j])*forces[i]/forces[j])
        coordinates.append(row)
    return coordinates


def constant_metric_linear_test(rows, forces):
    coordinates = normalized_tangent_rows(rows,forces)
    equations,target,noise = [],[],[]
    for j in (1,3,4):
        x,y,z = coordinates[j]
        equations.append([2*x*y,2*x*z,2*y*z])
        target.append(1-x*x-y*y-z*z)
        noise.append(1+x*x+y*y+z*z)
    # 消去前后两个非对角元。若 Gram 半正定，三个归一非对角元的绝对值均至多为一。
    first = [r[0].mid() for r in equations]
    last = [r[2].mid() for r in equations]
    dual = [first[(i+1)%3]*last[(i+2)%3]-first[(i+2)%3]*last[(i+1)%3] for i in range(3)]
    magnitude = abs(sum(a*b for a,b in zip(dual,target))).lower()
    bound = sum(abs(sum(a*r[k] for a,r in zip(dual,equations))).upper() for k in range(3))
    assert magnitude>bound>0, (magnitude,bound)
    print("任意常正半定对数质量度量的线性势排除，证书比值下界",(magnitude/bound).lower(),flush=True)
    error = (magnitude-bound)/(bound+sum(abs(a)*n for a,n in zip(dual,noise)))
    assert error>q(".0011")
    print("常度量在六个平方谱力上的最大相对误差下界",error.lower(),flush=True)


def verify():
    heights = (1342,36,1138,1649,2183,236)
    rows = pair["matched_rows"](heights,refine=True)
    width = q(".025")
    z = [(w+q(".423"))/width for w,_ in rows]
    forces,slopes = zip(*(radial_force_and_slope(parts) for _,parts in rows))
    product_prime,base = interpolated_curvatures(z,width,forces,slopes)
    for i,(h,base_curvature) in enumerate(zip(heights,base)):
        if i in (0,5):
            assert base_curvature < q("-.01"), (h,base_curvature)
        correction = q(".00025")+q(".001")*z[i]
        curvature = base_curvature+product_prime[i]*correction/width
        assert curvature > q(".003"), (h,curvature)
        print(h,"六次裸势的总曲率",base_curvature.str(6),
              "八次裸势的总曲率",curvature.str(6),flush=True)
    # 使两端总曲率恰为零时，Hermite 插值的最高次项系数。
    endpoint = [-width*base[i]/product_prime[i] for i in (0,5)]
    span = z[-1]-z[0]
    threshold = (endpoint[1]-endpoint[0])/span
    for i in range(1,5):
        quotient = endpoint[0]+threshold*(z[i]-z[0])
        assert base[i]+product_prime[i]*quotient/width > q(".009")
    eighth = factorial(7)*threshold/width**7
    normalized = eighth*(width*span)**8
    print("共同 C⁸ 势的八阶导数峰值下确界",eighth,"横坐标归一后",normalized,flush=True)
    assert q("5e11")<eighth<q("7e11") and 4<normalized<6
    squared_mass_coordinate(rows,forces,slopes)
    mass_curve_coordinate(rows,forces,slopes)
    constant_metric_linear_test(rows,forces)


if __name__=="__main__":
    verify()
