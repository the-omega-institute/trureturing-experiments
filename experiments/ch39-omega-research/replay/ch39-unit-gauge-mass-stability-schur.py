"""自由格质量 resolvent 与原九十个正子空间的质量延拓。"""
from itertools import product
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
numeric = run_path(str(ROOT/"ch39-cell-determinant-probe-inertia.py"))
area = run_path(str(ROOT/"ch39-joint-gauge-chiral-index-area.py"))
np,acb,arb,ctx = (numeric[k] for k in ("np","acb","arb","ctx"))
from flint import acb_mat
S = area["SCALE"]
DIM = 1036


def witness_bounds(data):
    exact = area["complex_product"]
    positive = area["positive_directions"]
    gram_upper = F(0)
    def with_norm(a,b,c,d):
        nonlocal gram_upper
        if a.shape==(DIM,DIM):
            re,im = exact(c.T,-d.T,c,d)
            gram_upper=max(gram_upper,F(numeric["row_norm"](re,im),S**2))
        return exact(a,b,c,d)
    minimum = F(1)
    with patch.dict(positive.__globals__,{"complex_product":with_norm}):
        for width,origins in area["BOXES"].items():
            for i,j in origins:
                lower = positive(*area["lower_matrix"](data,i,j,width))
                minimum=min(minimum,lower)
            print("已核原角盒",width,len(origins),float(minimum),float(gram_upper),flush=True)
    assert sum(map(len,area["BOXES"].values()))==90 and 0<gram_upper<F(1002,1000)
    assert minimum>F(1245,100000)
    slack=F(1,256)-F(1116,S)-F(1,10**6)
    return minimum/gram_upper+slack


def fourier_compressions(sites):
    roots=[acb(0,2*arb.pi()*k/13).exp() for k in range(13)]
    data=[]
    for k in product(range(13),repeat=4):
        z=[roots[j%13] for j in (*k,-sum(k))]
        b=arb(61)/40-sum(v.real for v in z)
        sins=[v.imag for v in z]
        total=sum(sins)
        d=b*b+sum(v*v for v in sins)-total*total/5
        assert d>arb(1)/49
        data.extend((1/d,2*b*b/(d*d)-1/d,*(2*b*v/(d*d) for v in sins)))
    transform=acb_mat([[roots[i*j%13]/13 for j in range(13)] for i in range(13)])
    for _ in range(4):
        out=transform*acb_mat(13,13**3*7,data)
        data=[out[a,7*((b*13+c)*13+d)+f]
              for b,c,d,a in product(range(13),repeat=4) for f in range(7)]
    raw = area["closed"]["prior"]["original"]["source"]["transport"](None)[1]
    c = [acb_mat([[h[2*i,2*j] for j in range(4)] for i in range(4)]) for h in raw]
    spin=[acb_mat(np.diag([1,1,-1,-1]).tolist()),*[(h-h.conjugate().transpose())*acb(0,1) for h in c]]
    coords=np.asarray(sites)
    indices=((coords[:,None]-coords[None,:])%13)@np.array([13**3,13**2,13,1])
    tables=[[np.zeros((13**4,4,4),dtype=np.int64) for _ in (0,1)] for _ in (0,1)]
    eye=acb_mat(np.eye(4,dtype=int).tolist())
    for index in np.unique(indices):
        block=data[7*index:7*index+7]
        for table,matrix in zip(tables,(eye*block[0],sum((t*x for t,x in zip(spin,block[1:])),acb_mat(4,4)))):
            re,im=area["quantize"](matrix)
            table[0][index],table[1][index]=re,im
    return [tuple(t[indices].transpose(0,2,1,3).reshape(DIM,DIM) for t in table) for table in tables]


def multiply(left,right):
    bound=numeric["row_norm"](right[0].T,right[1].T)
    packed=numeric["packed_right"](*right)
    result=[np.empty((DIM,DIM),dtype=np.int64) for _ in (0,1)]
    for i in range(0,DIM,96):
        rows=slice(i,i+96)
        re,im=numeric["exact_block"](left[0][rows],left[1][rows],packed,bound)
        result[0][rows]=(re+S//2)//S
        result[1][rows]=(im+S//2)//S
    return result


def hermitian_part(matrix):
    re,im=matrix
    return (np.rint((re+re.T)/2).astype(np.int64),
            np.rint((im-im.T)/2).astype(np.int64))


def norm_of_fixed(matrix):
    re,im=matrix
    assert np.array_equal(re,re.T) and np.array_equal(im,-im.T)
    levels,basis=np.linalg.eigh((re+1j*im)/S)
    u,v=[np.rint(z*S).astype(np.int64) for z in (basis.real,basis.imag)]
    diag=np.rint(levels*S).astype(np.int64)
    h=numeric["norm_residual"]((u.T,-v.T),(u,v),"identity",S**2)
    r=numeric["norm_residual"](matrix,(u,v),"eig",S**2,diag)
    assert h<1
    return F(int(np.max(abs(diag))),S)+r/(1-h)


def derivative_bounds(x,sites):
    e,d=fourier_compressions(sites)
    unit=F(DIM,S)
    # 将候选自由逆从复球取整至分母 S，并计入原逆的认证误差。
    x_error=unit+F(1,10**6)
    nx=norm_of_fixed(x)
    e,d=hermitian_part(e),hermitian_part(d)
    # Hermitian 部分保持真实误差界，二次取整最多再加一份。
    ed_error=2*unit
    ne=norm_of_fixed(e)+ed_error
    results=[]
    for middle in (e,d):
        approx=hermitian_part(multiply(multiply(x,middle),x))
        bound=norm_of_fixed(approx)
        # 定点连乘误差：第一乘积的剪位被 X 放大，第二乘积和厄米化各一次。
        bound+=unit*(nx+2)
        # -E <= D <= E，故二者真实范数都至多 ne。
        bound+=nx**2*ed_error+(2*nx+x_error)*x_error*ne
        results.append(bound)
    s_norm=nx+x_error
    exterior=7+ne*s_norm
    print("S、E、T*T、T*γ5T、补集逆范数上界",
          *(float(y) for y in (s_norm,ne,*results,exterior)),flush=True)
    return results[0],results[1],exterior


def verify():
    ctx.prec=128
    data=area["certificate_data"]()
    sites=area["closed"]["paths"]()[1]
    t2,z,c=derivative_bounds(data[0],sites)
    reserve=witness_bounds(data)
    step=F(7,10000)
    assert step*c<1 and step*7<1
    motion=step*z+t2*step**2*c/(1-step*c)
    print("可用物理裕量、质量半宽、最大Schur漂移",float(reserve),float(step),float(motion),flush=True)
    assert motion<reserve
    print("Wilson质量闭区间",(F(139,40)-step,F(139,40)+step),flush=True)


if __name__=="__main__":
    verify()
