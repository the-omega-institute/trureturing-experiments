"""以球算术边权及分块高斯整数残差认证 707 站单胞 Schur 惯性。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
cell = run_path(str(ROOT/"ch39-cell-determinant-probe-spatial.py"))
np, acb, arb, ctx = (cell[k] for k in ("np","acb","arb","ctx"))
prior = cell["closed"]["prior"]
original = prior["original"]
GREEN_SCALE = 2**32
SCALE = 2**22
CHUNK = 96


def rounded(block, scale):
    values = [np.empty((4,4),dtype=np.int64) for _ in (0,1)]
    for i,j in np.ndindex(4,4):
        z = scale*block[i,j]
        a,b = round(float(z.real)),round(float(z.imag))
        assert abs(z-acb(a,b)) < 1
        values[0][i,j],values[1][i,j] = a,b
    return values


def green_and_coefficients(sites):
    from flint import acb_mat
    roots = [acb(0,2*arb.pi()*j/13).exp() for j in range(13)]
    _,hops = original["source"]["transport"](None)
    coeff = [acb_mat([[v[2*i,2*j] for j in range(4)] for i in range(4)]) for v in hops]
    g5 = acb_mat(np.diag([1,1,-1,-1]).tolist())
    spin = [g5]+[(c-c.conjugate().transpose())*acb(0,1) for c in coeff]
    green = original["green_table"](roots,spin)
    coords = np.array(sites,dtype=int)
    ids = ((coords[:,None]-coords[None,:])%13) @ np.array([13**3,13**2,13,1])
    tables = [np.zeros((13**4,4,4),dtype=np.int64) for _ in (0,1)]
    for code in np.unique(ids):
        delta = tuple(int(j) for j in np.unravel_index(code,(13,)*4))
        re,im = rounded(green(delta),GREEN_SCALE)
        tables[0][code],tables[1][code] = re,im
    dim = 4*len(sites)
    return tuple(t[ids].transpose(0,2,1,3).reshape(dim,dim) for t in tables),coeff


def fixed(matrix):
    return tuple(np.rint(part*SCALE).astype(np.int64) for part in (matrix.real,matrix.imag))


def row_norm(a,b):
    # 以下界也覆盖每行、每列累加时的任意部分和。
    assert 2*a.shape[1]*max(int(np.max(abs(v))) for v in (a,b)) < 2**62
    return int(np.max(np.sum(abs(a)+abs(b),axis=1)))


def packed_right(re,im):
    # 转置并保留连续内积维，三次数组乘法实现复乘。
    return tuple(np.ascontiguousarray(a.T) for a in (re,im,re+im))


def exact_block(lr,li,right,bound):
    # 对 int64 内积，先在 Python 整数中界定所有实、虚积与交叉和。
    assert int(np.max(abs(lr))+np.max(abs(li)))*bound < 2**60
    def multiply(x,y):
        return np.einsum("ik,jk->ij",np.ascontiguousarray(x),y,
                         dtype=np.int64,optimize=False)
    ac = multiply(lr,right[0])
    bd = multiply(li,right[1])
    return ac-bd,multiply(lr+li,right[2])-ac-bd


def norm_residual(left, right, kind, scale, eig=None):
    """整数形式的 I-AB 或 AB-BD，返回谱范数及无穷范数共用的有理上界。"""
    rr,ri = right
    dim = rr.shape[0]
    bound = row_norm(rr.T,ri.T)
    packed = packed_right(rr,ri)
    columns = np.zeros(dim,dtype=np.int64)
    highest = 0
    for start in range(0,dim,CHUNK):
        stop = min(start+CHUNK,dim)
        a,b = exact_block(left[0][start:stop],left[1][start:stop],packed,bound)
        if kind=="identity":
            idx = np.arange(stop-start)
            a[idx,start+idx] -= scale
        else:
            a -= rr[start:stop]*eig
            b -= ri[start:stop]*eig
        # 对余项只需 L1 模长上界。总和与每列累加均以无溢出的界保护。
        assert max(int(np.max(abs(v))) for v in (a,b))*2*dim < 2**62
        mag = abs(a)+abs(b)
        columns += np.sum(mag,axis=0)
        highest = max(highest,int(np.max(np.sum(mag,axis=1))))
    return Fraction(max(highest,int(columns.max())),scale)


def certify_inverse(g):
    dim = g[0].shape[0]
    floating = (g[0]+1j*g[1])/GREEN_SCALE
    inverse = np.linalg.inv(floating)
    del floating
    approx = fixed((inverse+inverse.conj().T)/2)
    del inverse
    assert np.array_equal(approx[0],approx[0].T) and np.array_equal(approx[1],-approx[1].T)
    xnorm = Fraction(row_norm(*approx),SCALE)
    residual = norm_residual(g,approx,"identity",GREEN_SCALE*SCALE)
    total = residual+Fraction(dim,GREEN_SCALE)*xnorm
    assert total < 1
    error = xnorm*total/(1-total)
    print("自由逆候选的无穷范数、整数残差、含舍入残差、严格逆误差上界",
          *(float(v) for v in (xnorm,residual,total,error)),flush=True)
    return approx,error


def stiffness(edges, sites, coeff, index, base):
    a,b = cell["source"]["clocks"](index)
    alpha,beta = [acb(0,v).exp().arg() for v in (a,b)]
    off = {site:4*i for i,site in enumerate(sites)}
    re,im = [v.copy() for v in base]
    for (x,j),(p,q) in edges.items():
        y = cell["shift"](x,cell["STEPS"][j])
        h,k = rounded(coeff[j]*(acb(0,p*alpha+q*beta).exp()-1),SCALE)
        u,v = slice(off[x],off[x]+4),slice(off[y],off[y]+4)
        re[u,v] += h
        im[u,v] += k
        re[v,u] += h.T
        im[v,u] -= k.T
    return re,im


def certified_inertia(matrix,error):
    re,im = matrix
    assert np.array_equal(re,re.T) and np.array_equal(im,-im.T)
    floating = (re+1j*im)/SCALE
    eig,vecs = np.linalg.eigh(floating)
    del floating
    u,v = fixed(vecs)
    del vecs
    diag = np.rint(eig*SCALE).astype(np.int64)
    # 对角候选是证书的精确输入。浮点本征值自身不承担误差保证。
    assert int(np.max(abs(diag)))*max(int(np.max(abs(z))) for z in (u,v)) < 2**60
    orth = norm_residual((u.T,-v.T),(u,v),"identity",SCALE**2)
    resid = norm_residual(matrix,(u,v),"eig",SCALE**2,diag)
    assert orth < 1
    # sqrt(1+h) <= 1+h，sqrt(1-h) >= 1-h。
    condition = (1+orth)/(1-orth)
    motion = resid/(1-orth)+condition*error
    gap = Fraction(int(np.min(abs(diag))),SCALE)-motion
    assert gap>0
    counts = (int(np.sum(diag<0)),int(np.sum(diag>0)))
    assert sum(counts)==len(diag)
    print("正交残差、谱残差、相似变换后误差上界、Schur严格隙下界、惯性",
          *(float(x) for x in (orth,resid,motion,gap)),counts,flush=True)
    return counts,gap


def verify():
    ctx.prec=112
    original_edges,_ = cell["closed"]["paths"]()
    edges = cell["corner_addresses"](original_edges)
    sites = sorted({y for x,j in edges for y in (x,cell["shift"](x,cell["STEPS"][j]))})
    assert len(sites)==707 and len(edges)==1386
    g,coeff = green_and_coefficients(sites)
    print("完整自由格的707站压缩已用区间取整",flush=True)
    base,error = certify_inverse(g)
    del g
    free,gap = certified_inertia(base,error)
    assert free==(1414,1414)
    for n in (48067,48068):
        matrix = stiffness(edges,sites,coeff,n,base)
        # 每站至多五条入边、五条出边，每条跳的一个自旋行至多四项。
        actual,gap = certified_inertia(matrix,error+Fraction(40,SCALE))
        del matrix
        assert actual==free
        print(n,"完整周期格净指数",actual[0]-free[0],"Schur严格隙下界",float(gap),flush=True)


if __name__ == "__main__":
    verify()
