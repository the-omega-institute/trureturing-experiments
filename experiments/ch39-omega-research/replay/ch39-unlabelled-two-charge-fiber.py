"""第 12182 枚的单位荷与双荷整塔行列式的联合原像及两圈端点。"""
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from flint import acb, arb, arb_mat, ctx

ROOT=Path(__file__).resolve().parent
prior=run_path(str(ROOT/"ch39-hypercharge-fiber.py"))
atlas=prior["global_inverse"]["atlas"]
charges=(1,2)


def charged_symbol(model,q):
    # 传入的 ph 已是倍角相位，恒定 Berry 输运与原边符号也取 q 次幂。
    base=model["matrix"](0,{})
    clocks=[]
    for i,j,d,g in model["edges"]:
        base[i,j]=-(g**q)
        base[j,i]=base[i,j].conjugate()
        if d in (724,804):
            assert j<9
            clocks.append((i,j,d,base[i,j]))
    block=prior["global_inverse"]["blocks"]
    heavy=block(base,range(9,19),range(9,19))
    link=block(base,range(9),range(9,19))
    assert heavy.det().real>0
    ref=block(base,range(9),range(9))-link*heavy.inv()*link.conjugate().transpose()
    def schur(ph):
        result=type(ref)(ref)
        for i,j,d,g in clocks:
            diff=g*(ph.get(d,1)-1)
            result[i,j]+=diff
            result[j,i]+=diff.conjugate()
        return result
    return schur


def evaluate(functions,xy):
    values=[]
    jac=[]
    for fun,q in zip(functions,charges):
        # 误差及曲率预先转回原始两角坐标。
        v,d=atlas_evaluate([fun],[q*t for t in xy])
        values.append(v[0])
        jac.append([q*d[0,j] for j in range(2)])
    return values,arb_mat(jac)


atlas_evaluate=atlas["evaluate"]


def numerical_roots(functions):
    mesh=np.array(list(product(np.linspace(.021,1.979,41),repeat=2)))
    xy=mesh.copy()
    coeff=[]
    for fun,q in zip(functions,charges):
        coeff.append([(q*k,q*l,complex(c)) for k,l,c in fun[0]])
    for _ in range(65):
        fv=[]; jv=[]
        for row in coeff:
            k,l,c=np.array(row).T
            terms=c[None,:]*np.exp(1j*np.pi*(xy[:,0,None]*k+xy[:,1,None]*l))
            fv.append(terms.real.sum(axis=1))
            jv.append(np.stack([-(terms.imag*(np.pi*s.real)).sum(axis=1) for s in (k,l)],axis=1))
        y=np.stack(fv,axis=1)
        j=np.stack(jv,axis=1)
        # 浮点只给候选，奇异处迭代出界不作为覆盖证据。
        good=abs(np.linalg.det(j))>1e-12
        delta=np.zeros_like(xy)
        delta[good]=np.linalg.solve(j[good],y[good,:,None])[:,:,0]
        xy=(xy-delta/np.maximum(1,np.linalg.norm(delta,axis=1)/.22)[:,None])%2
    roots={}
    for v,f in zip(xy,y):
        if np.max(abs(f))<1e-9:
            roots[tuple(np.round(v,6))]=v
    return [p for _,p in sorted(roots.items())]


def verify():
    model,_,_=prior["charged"]["equal"]["shell"]()
    ctx.prec=288
    actual=model["phases"](acb.zeta_zero(12182).imag)
    sites=model["sites"]
    perm=[sites.index((x,z,y)) for x,y,z in sites]
    edges={(i,j):(d,g) for i,j,d,g in model["edges"]}
    for (i,j),(d,g) in edges.items():
        a,b=perm[i],perm[j]
        if d in (724,804):
            assert a<b
        dd,u=edges[min(a,b),max(a,b)]
        assert d==dd
        if a>b:
            u=u.conjugate()
        assert abs(u-g.conjugate())<arb("1e-40")
    funcs=[]
    for q in charges:
        schur=charged_symbol(model,q)
        ph={k:z**q for k,z in actual.items()}
        f=atlas["fourier"](schur,ph,sites=())[0]
        funcs.append((f[0],f[1],q*q*f[2]))
        print("荷及相对阈值",q,(schur(ph).det().real/schur({}).det().real).log().str(17))
    centers=[]
    for raw in numerical_roots(funcs):
        c=[arb(float(z)) for z in raw]
        for _ in range(3):
            v,j=evaluate(funcs,c)
            step=j.solve(arb_mat([[y] for y in v]))
            c=[(t-step[i,0]).mid() for i,t in enumerate(c)]
        centers.append(c)
    assert len(centers)==4
    print("数值候选",len(centers),flush=True)
    tol=arb("1e-8").expm1().upper()
    wide=arb(1)/32768
    for a,b in combinations(centers,2):
        assert any(abs(i-j)>2*wide for i,j in zip(a,b))
    assert all(wide<z<2-wide for c in centers for z in c)
    with patch.dict(atlas["cover"].__globals__,{"evaluate":evaluate}):
        atlas["certify_root_boxes"](funcs,centers,arb("1e-20"))
        counts=atlas["cover"](funcs,centers,wide,tol)
    print("全域叶格",counts,flush=True)
    refs=prior["charged"]["spectra"](model,35,radius_text="1e-11")
    frozen=run_path(str(ROOT/"ch39-three-readout-holdout16-decode.py"))["Decoder"]
    modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4) if k<=tuple(-z%13 for z in k)]
    probe=SimpleNamespace(density=prior["density"],modes=modes,trig=[(2*arb.pi()*j/13).sin_cos() for j in range(13)])
    records=[]
    for center in centers:
        v,j=evaluate(funcs,center)
        inv=j.inv()
        radius=wide
        residual=max(abs(z) for z in v)
        for _ in range(3):
            derivative=max(sum(abs(inv[i,k])*funcs[k][2]*radius for k in (0,1)) for i in (0,1))
            assert derivative<1
            radius=(prior["stability"]["norm"](inv)*(tol+residual)/(1-derivative)).upper()
        angles=[x*arb.pi() for x in center]
        r=radius*arb.pi()
        box=[v+arb(0,r.upper()) for v in angles]
        ans=frozen.classify_box(probe,box)
        assert ans=="zero" and r<arb("1.405e-6")
        readouts=[]
        for rad in (arb(0),r):
            masses=prior["mass_bounds"](model,angles,rad)
            tables=[a+12*b for a,b in zip(refs,masses)]
            readouts.append(prior["charged"]["endpoint"](tables,arb("-.25"),arb("24.21"))[0])
        records.append((angles,r,ans,*readouts))
        print([v.str(13) for v in angles],r.str(8),ans,readouts[0].str(13),readouts[1].str(13),flush=True)
    for i,j in ((0,3),(1,2)):
        assert all(abs(a+b-2*arb.pi())<arb("1e-17") for a,b in zip(records[i][0],records[j][0]))
    eps=arb("1e-8")
    for i in (0,3):
        for j in (1,2):
            assert records[j][4].lower()-records[i][4].upper()>arb(".00012")
    assert abs((records[2][0][0]-model["a"]*acb.zeta_zero(12182).imag).sin())<arb("1e-17")
    return records


if __name__=="__main__":
    verify()
