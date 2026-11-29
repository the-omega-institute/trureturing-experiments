"""由有限 Wilson 矩阵直接复核三阶几何权及绝对行列式对代复制的读数。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

face = run_path(str(Path(__file__).with_name("ch39-induced-wilson-face.py")))
model = face["model"]
sites = face["sites"]


def spin_matrices():
    pauli = [((0,1),(1,0)),((0,acb(0,-1)),(acb(0,1),0)),((1,0),(0,-1))]
    return [acb_mat([[matrix[i%2][j%2] if i//2!=j//2 else 0 for j in range(4)]
                     for i in range(4)]) for matrix in pauli]


def finite_readout(height,charges):
    spec = model["spectrum"]
    clock = spec["geo"]["phases"](height)
    pole = spec["model"]["pole"]
    tuned = set(spec["model"]["shell"]["soft"]["star"]["orbit"])
    delta = spec["model"]["delta"](height)
    identity = acb_mat([[int(i==j) for j in range(4)] for i in range(4)])
    gamma = spin_matrices()
    spin_steps = {}
    phases = {}
    weights = {}
    for i,j in spec["edges"]:
        v = tuple(b-a for a,b in zip(sites[i],sites[j]))
        length = arb(sum(x*x for x in v)).sqrt()
        direction = sum((g*x for x,g in zip(v,gamma)),acb_mat(4,4))/length
        w = 1-delta if pole in (i,j) and (i in tuned or j in tuned) else arb(1)
        spin_steps[i,j] = (identity-direction)*w
        spin_steps[j,i] = (identity+direction)*w
        phases[i,j] = spec["bare_phase"](i,j,clock)
        phases[j,i] = phases[i,j].conjugate()
        weights[i,j] = w
    geom = face["geometric_weights"]()
    eps = arb(1)/10**10
    def action(n):
        k = acb_mat(76,76)
        for (i,j),block in spin_steps.items():
            u = phases[i,j]**n
            for a in range(4):
                for b in range(4):
                    k[4*j+a,4*i+b] = block[a,b]*u
        det = acb_mat([[int(i==j)-eps*k[i,j] for j in range(76)] for i in range(76)]).det()
        assert det.imag.contains(0) and det.real>0
        third = (k*k*k).trace()/3
        triangles = arb(0)
        for (i,j,l),ratio in geom.items():
            loop = (phases[i,j]*phases[j,l]*phases[l,i])**n
            triangles += weights[i,j]*weights[j,l]*weights[i,l]*ratio*loop.real
        assert (third+8*triangles).contains(0)
        return -det.real.log()/eps**3, third.real
    flat,flat_third = action(0)
    responses = {0:(arb(0),arb(0))}
    for n in sorted(set(charges)-{0}):
        value,third = action(n)
        responses[n] = (value-flat,third-flat_third)
    return responses


def charge_spectrum(rep):
    dims = Counter()
    for (p,q,s,n),count in rep:
        dims[n] += abs(count)*(p+1)*(q+1)*(p+q+2)*(s+1)//2
    return dims


def read(rep,blocks):
    return sum(count*blocks[n][0] for n,count in rep.items())


def verify():
    classify = run_path(str(Path(__file__).with_name("ch39-global-form-ledger.py")))
    base = classify["base"]
    direct = [charge_spectrum(rep) for rep in classify["enumerate_ledgers"](4,1)]
    allowed = []
    for limit in range(2,17,2):
        rows = base["species"](limit)
        allowed.extend((limit,charge_spectrum(rep)) for rep in base["census"](rows,limit)[1])
    charges = {n for rep in direct+[r for _,r in allowed] for n in rep}
    one = {1:6,2:3,3:2,4:3,6:1}
    with ctx.workprec(180):
        for n in (2346312,2346344):
            blocks = finite_readout(acb.zeta_zero(n).imag,charges)
            reference = read(one,blocks)
            coefficient = sum(count*blocks[j][1] for j,count in one.items())
            assert abs(reference-coefficient) < arb("0.096")
            others = [abs(read(rep,blocks)-reference) for rep in direct if rep!=one]
            candidates = [(limit,read(rep,blocks)) for limit,rep in allowed]
            ordered = sorted(candidates,key=lambda row:float(row[1]))
            gaps = [b[1]-a[1] for a,b in zip(ordered,ordered[1:])]
            at_first = n==2346312
            assert len(ordered)==6 and sum(rep==one for rep in direct)==2
            assert min(others)>(4354 if at_first else 4370)
            assert min(gaps)>(450 if at_first else 780)
            assert [m for m,_ in ordered]==([4,8,12,14,16,16] if at_first else [4,8,14,12,16,16])
            assert abs(reference-arb("5913.487636" if at_first else "5604.397780"))<arb("0.000001")
            print(n,"单代有限读数",reference,"三步项",coefficient)
            print("直积具有相同荷简并者",sum(rep==one for rep in direct),"其余至标准读数最小间距",min(others))
            print("全商六种候选",[(m,round(float(v),4)) for m,v in ordered],"最小间距",min(gaps))


if __name__=="__main__":
    verify()
