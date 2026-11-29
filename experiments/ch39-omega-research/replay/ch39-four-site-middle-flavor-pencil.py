"""六味与共同 CKM 约束全部六种极点加轨道的非平凡字符系数。"""
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

root = Path(__file__).resolve().parent
geom = run_path(str(root/"ch39-unmarked-site-chord-response.py"))
data = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
standard_matrix = run_path(str(root/"ch39-shell-clock-ckm-blocks.py"))["standard_matrix"]


def middle_root_ratio():
    box = [arb(c,arb(w).upper()) for c,w in zip(data["CENTERS"],data["WIDTHS"])]
    matrix = standard_matrix(*(x.sin() for x in box[6:9]),box[9])
    weight = [[abs(x)**2 for x in row] for row in matrix]
    up,down = ([v*v for v in box[i:i+3]] for i in (0,3))

    def arrays(left,right):
        ratio = [[a/b for b in right] for a in left]
        det = ratio[0][0]*ratio[1][1]*ratio[2][2]
        return ratio,[[det/v for v in line] for line in ratio],det

    def weighted(arr):
        return sum(weight[i][j]*arr[i][j] for i in range(3) for j in range(3))

    a,b,det = arrays(up,down)
    e1,e2 = weighted(a),weighted(b)
    def poly(x):
        return ((x-e1)*x+e2)*x-det
    assert all(poly(arb(x))>0 for x in (".01","30"))
    assert all(poly(arb(x))<0 for x in ("90","300000"))
    lo = arrays([x.lower() for x in up],[x.upper() for x in down])
    hi = arrays([x.upper() for x in up],[x.lower() for x in down])
    def difference(index,factor):
        return weighted([[hi[index][i][j]-factor*lo[index][i][j] for j in range(3)] for i in range(3)])
    assert difference(0,arb("1.082"))>0 and difference(1,arb("1.197"))<0
    correction = (1+arb(90)/300000+arb(".01")/300000)*(1+arb(".01")/30+arb(".01")/300000)
    assert arb("1.197")*correction/arb("1.082") < arb("1.107")


@cache
def window(number):
    halfpiece = arb(1)/(200*64)
    center = acb.zeta_zero(number).imag
    rows = (0,1,6,9,10,11)
    samples = {site:[[],[]] for site in rows}
    condition = {site:arb(1) for site in rows}
    for j in range(64):
        h = center+(2*j+1-64)*halfpiece+arb(0,halfpiece.upper())
        up,down = (geom["light_basis"](h,q)[1] for q in (4,-2))
        left = geom["light_basis"](h,1)[1]
        for site in rows:
            left_moduli = [abs(left[site,k]) for k in range(3)]
            lo = min(x.lower() for x in left_moduli)
            if lo>0:
                condition[site] = max(condition[site],max(x.upper() for x in left_moduli)/lo)
            else:
                condition[site] = arb.pos_inf()
            for k in (1,2):
                samples[site][k-1].append(abs(up[site,k])**2/abs(down[site,k])**2)
    return {i:([(min(x.lower() for x in arr),max(x.upper() for x in arr)) for arr in values],condition[i])
            for i,values in samples.items()}


def verify():
    with ctx.workprec(160):
        middle_root_ratio()
        witnesses = ((0,24,14),(1,294,704),(6,544,94),(9,94,527),(10,94,315),(11,94,527))
        sites = geom["shell"]["geo"]["sites"]
        pole = geom["shell"]["soft"]["pole"]
        representatives = {min(i,sites.index((y,z,x)),sites.index((z,x,y)))
                           for i,(x,y,z) in enumerate(sites) if i!=pole}
        assert representatives == {i for i,_,_ in witnesses}
        tag = {(i,j):d for i,j,d,_ in geom["shell"]["geo"]["edges"]}
        floors = ("1070","721","1.033","1.253","1.194","4.311")
        for (site,lo,hi),floor in zip(witnesses,floors):
            x,y,z = sites[site]
            support = sorted((site,sites.index((y,z,x)),sites.index((z,x,y)),pole))
            assert all(tag.get(e) not in (724,804) for e in combinations(support,2))
            (low,klo),(high,khi) = window(lo)[site], window(hi)[site]
            bound = min(x[0] for x in high)/(arb("1.107")*max(x[1] for x in low))
            assert bound>arb(floor)
            assert klo.is_finite() and khi.is_finite()
            mass_cond = (arb(data["CENTERS"][5])+arb(data["WIDTHS"][5]))/(arb(data["CENTERS"][3])-arb(data["WIDTHS"][3]))
            defect = (bound.sqrt()-1)/(mass_cond*(klo+bound.sqrt()*khi))
            floors_phase = {0:"0.000525",1:"0.000517",6:"0.00000448",9:"0.00000194",10:"0.000000700",11:"0.0000114"}
            assert defect>arb(floors_phase[site])
            print(site,lo,hi,bound,defect)


if __name__=="__main__":
    verify()
