"""Bracket the probability of a four-block preparation in a three/four-block experiment."""
from fractions import Fraction
from functools import lru_cache
import json
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, arb_series, ctx

# Bounds in units of 1/1600000, phase coefficient and three clock coefficients.
CELLS = [
    (0, 892800, '0.508748275572', ['2.151596419692', '18.242369416718', '-0.865826175025']),
    (1529600, 1530700, '0.533704873714', ['-44.291114175144', '373.861098657562', '-302.036403014868']),
    (1530700, 1531800, '0.533704857922', ['-44.277630664235', '373.680862517010', '-301.860452061212']),
    (1531800, 1534000, '0.533701526438', ['-44.261301387574', '373.388465319563', '-301.579508463124']),
    (1534000, 1538400, '0.533694878797', ['-44.228644837938', '372.804963553136', '-301.019051227907']),
    (1538400, 1547200, '0.533681644511', ['-44.163341049725', '371.643105454168', '-299.903825014024']),
    (1547200, 1564800, '0.533655417497', ['-44.032780849296', '369.339772202365', '-297.695875639864']),
    (1564800, 1600000, '0.533603910635', ['-43.771927723807', '364.813077963962', '-293.368033356697']),
]


def certify(directory, data_path):
    angular = run_path(str(directory/"ch39-six-face-angular-action.py"))
    model = angular["reference"]["invariant"]["flavor"]
    previous = run_path(str(directory/"ch39-six-of-seven-arrival-times.py"))
    ctx.prec,ctx.cap = 224,3
    targets = previous["reference_clocks"]()[:3]
    reference = [targets[0], (4*targets[0]-targets[1])/12,
                 (15*targets[0]-6*targets[1]+targets[2])/360]
    bounds = [(arb(l)**2,arb(h)**2) for l,h in
              ((".003731",".003733"),(".04182",".04184"),(".22500",".22502"))]
    bounds.append((arb(".00003079"),arb(".00003081")))
    rate = model["geom"]["b"]-model["geom"]["a"]

    def standard(x,k):
        lo,hi=bounds[k]
        return (2*x-hi-lo)/(hi-lo)

    def normalized_phase(angle):
        return (standard(angular["up"](angle)-angular["up_error"],0),
                standard(angular["cp"](angle),3))

    def radial(a,h):
        u = a*a/(h*h+a*a)
        v = u*u/(1+3*u)
        return [u/reference[0],v/reference[1],(v*u/(1+8*u))/reference[2]]

    zeros=[v.imag for v in acb.zeta_zeros(1,4097)]
    measured=[normalized_phase(rate*h) for h in zeros[:-1]]
    pairs=[(radial(8,h),radial(6,h)) for h in zeros[:-1]]
    for lower,upper,p_dec,coeffs in CELLS:
        lo,hi=arb(lower)/1600000,arb(upper)/1600000
        p=arb(p_dec)
        coefficients=[arb(c) for c in coeffs]
        def linear(values):
            return sum(c*v for c,v in zip(coefficients,values,strict=True))
        const=sum(coefficients)
        for (up,j),(four,three) in zip(measured,pairs,strict=True):
            score=p*up-(1-p)*j+const
            high,low=linear(four),linear(three)
            for q in (lo,hi):
                assert score-q*high-(1-q)*low > 1, (lo,hi,q,score)
        top=8**2/(8**2+zeros[-1]**2)
        if coefficients[0]<0:
            # After factoring out u, the negative constant controls the entire tail.
            assert coefficients[2]<0 and coefficients[0]/reference[0]+coefficients[1]*top/reference[1]<0
            tail=arb(0)
        else:
            # All positive terms increase with u and the negative terms decrease the upper bound.
            tail=sum(c*v for c,v in zip(coefficients,radial(8,zeros[-1]),strict=True) if c>0)
        def phase_test(t):
            u,j=normalized_phase(t)
            return p*u-(1-p)*j+const-tail
        def check(left,right,depth):
            t=(left+right)/2
            radius=(right-left)/2
            local=arb_series([t+arb(0,radius),1],prec=2)
            if phase_test(t)-radius*phase_test(local)[1].abs_upper()>1:
                return
            assert depth<14,(lo,hi,t,phase_test(t))
            check(left,t,depth+1)
            check(t,right,depth+1)
        for k in range(256):
            check(k*arb.pi()/256,(k+1)*arb.pi()/256,0)
        print("excluded four-block probabilities",lo.str(10),hi.str(10),flush=True)

    evaluate=model["reference_readout"]()
    amplitude=angular["reference"]["C"]

    @lru_cache(None)
    def actual(i):
        h=acb.zeta_zero(i).imag
        phase=(amplitude*(rate*h).cos()).acos()/3
        a,b,c,j=evaluate(acb(0,phase).exp())
        z=[standard(v,k) for k,v in enumerate((c*c,b*b*(1-c*c),a*a*(1-c*c),j))]
        return radial(6,h),radial(8,h),z

    def rational_number(frac):
        return arb(frac.numerator)/frac.denominator

    ts=[arb(i)/3 for i in range(4)]
    bernstein=arb_mat([[comb(3,j)*t**j*(1-t)**(3-j) for j in range(4)] for t in ts])
    cells=json.loads(data_path.read_text())
    last=Fraction("0.5584")
    for item in cells:
        low,high=Fraction(item["lo"]),Fraction(item["hi"])
        assert low==last and low<high
        last=high
        q0,q1=map(rational_number,(low,high))
        ids=item["ids"]
        assert len(set(ids))==len(ids)
        columns=[actual(i) for i in ids]
        angular_rows=[[col[2][k] for col in columns] for k in range(4)]
        evaluations=[]
        for t in ts:
            q=q0+(q1-q0)*t
            rows=[[1]*len(ids)]+[[(1-q)*c[0][j]+q*c[1][j] for c in columns] for j in range(3)]
            rhs=[1,1,1,1]
            if "labels" in item:
                labels=item["labels"]
                def signed(j):
                    return [x if j>0 else -x for x in angular_rows[abs(j)-1]]
                anchor=signed(labels[0])
                for j in labels[1:]:
                    rows.append([x-y for x,y in zip(signed(j),anchor,strict=True)])
                    rhs.append(0)
            else:
                for k,weight in enumerate(item["weights"],4):
                    rows.append([int(i==k) for i in range(len(ids))])
                    rhs.append(arb(weight))
            mat=arb_mat(rows)
            det=mat.det()
            w=mat.solve(arb_mat([[v] for v in rhs])).entries()
            z=[sum(b*v for b,v in zip(w,row,strict=True)) for row in angular_rows]
            # Cramer's rule makes each of these products a polynomial of degree at most three.
            evaluations.append([det*v for v in [1,*w,*[1+x for x in z],*[1-x for x in z]]])
        coefficients=bernstein.solve(arb_mat(evaluations)).entries()
        direction=1 if coefficients[0]>0 else -1
        assert all(direction*c>0 for c in coefficients),item
    assert last==Fraction("0.9549")
    print("continuous interval covered by",len(cells),"positive Bernstein certificates")


if __name__=="__main__":
    certify(Path(__file__).resolve().parent, Path(__file__).with_suffix(".json"))
