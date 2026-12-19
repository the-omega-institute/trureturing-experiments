"""Exact opposed-z joint mark bound using the pinned 279-letter source."""
import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import lcm
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
sys.set_int_max_str_digits(0)
R157 = Path(__file__).resolve().with_name("flat-product-phase-common-word.py")
R157_SHA = "6a82a68fe87a5c557b1eae7a3b294986deb388ed5db9f6a9fcbf25a2e94fe0d0"
assert sha256(R157.read_bytes()).hexdigest() == R157_SHA
prior = run_path(str(R157))
A, B, S, L, TAU = [prior[key] for key in ("A", "B", "S", "L", "TAU")]
LOWER, UPPER = prior["LOWER"], prior["UPPER"]
GRID = 10**80
UNIT, DONOR = 7, 3
LO, HI = -42, 70
DEFAULT_PROBES = ("52.36218270265455", "52.36218270265454", "52.36218270265464:generic")

def floor_ceiling(q, grid=GRID):
    return [int((q*grid).__floor__()), int((q*grid).__ceil__())]

def common_integer_coefficients(r):
    a, p, n = A-r, B+r, 1-A-B
    beta = 1-F(8,125)-2*r
    beta_equal = 1-2*r
    vals = (a,p,n,A,B,beta,beta_equal)
    den = lcm(*(v.denominator for v in vals))
    return den, tuple(int(den*v) for v in vals)

def charge_dp(r, theta, x, y, refined):
    # Bernoulli: h**7 >= 1+7*(h-1) >= y. A donor upper mark is h**(-3).
    h = 1 + F(((y-1)*10**40/UNIT).__ceil__(),10**40)
    assert h**UNIT >= y and x*h**DONOR < 1
    assert (B-S)/(B-r)<x<1<y
    # Score bounds. Negative score is rounded up to LO. Positive overflow
    # discards the trajectory from the charge. It continues with proper marginals.
    scores = range(LO, HI+1)
    nstates = len(scores)
    powers = [h**i for i in range(HI+1)]
    values = [[max(0, ((theta-powers[max(i,j,0)])*GRID).__floor__())
               for j in scores] for i in scores]
    den, (a,p,n,aa,bb,beta,beta_equal) = common_integer_coefficients(r)
    zeros = [0]*nstates
    # The last two steps only need the generic two-recipient shared-overlap
    # lemma. Prefix steps compare z, and either the four greedy conditional
    # latent mark corners or the generic equal-Born overlap lemma.
    for depth in range(279,0,-1):
        new = []
        terminal = depth >= 278
        for i in range(nstates):
            i_down, i_up = max(0,i-DONOR), i+UNIT
            row = values[i]
            down_row = values[i_down]
            up_row = values[i_up] if i_up < nstates else zeros
            next_row = []
            for j in range(nstates):
                j_down, j_up = max(0,j-DONOR), j+UNIT
                base = row[j]
                left_rec = up_row[j]
                right_rec = row[j_up] if j_up < nstates else 0
                both_rec = up_row[j_up] if j_up < nstates else 0
                if terminal:
                    bound = min((beta-2*p)*base+p*(left_rec+right_rec),
                                (beta-p)*base+p*both_rec)
                else:
                    # Opposed z reports pair R with D and D with R.
                    other = down_row[j_up] if j_up < nstates else 0
                    zval = n*base+p*(up_row[j_down]+other)
                    if refined:
                        both_donors = down_row[j_down]
                        one_donor_shift = down_row[j]+row[j_down]
                        # Affine in independently varying d/u TV distances.
                        same = a*both_donors+p*both_rec+n*base
                        donor_delta = a*(one_donor_shift-both_donors)-aa*base
                        rec_delta = bb*(left_rec+right_rec)-p*both_rec-bb*base
                        equal = same+min(0,donor_delta)+min(0,rec_delta)
                    else:
                        equal = min((beta_equal-2*p)*base+p*(left_rec+right_rec),
                                    (beta_equal-p)*base+p*both_rec)
                    bound = min(zval,equal)
                assert bound >= 0
                next_row.append(bound//den)
            new.append(next_row)
        # Monotonicity is required to round the score upwards and to pad marks.
        assert all(new[i][j]>=new[i+1][j] for i in range(nstates-1) for j in range(nstates))
        assert all(new[i][j]>=new[i][j+1] for i in range(nstates) for j in range(nstates-1))
        values = new
    return F(values[-LO][-LO],2*GRID), h, sha256(json.dumps(values,separators=(",",":")).encode()).hexdigest()

def check_conditional_mark_rows():
    # Check the entire prefix grouped menu from R131 for the high/low support
    # hypothesis. Ordered groups are high,low on each active edge, then neutral.
    alpha,beta = A-S/2,B+S/2
    routing = F((2**48*S/(2*alpha)).__floor__(),2**48)
    idle = (F(1),)
    single = (A,B,1-A-B)
    shared = (A,B,A,B,1-2*(A+B))
    menu = [(idle,idle),(single,(A-S,B+S,1-A-B))]
    for t in (-routing,routing):
        menu.append((shared,(alpha*(1+t),beta*(1+t),alpha*(1-t),beta*(1-t),shared[-1])))
    for k in (0,2):
        menu.append((shared,tuple(p+S*((i==k+1)-(i==k)) for i,p in enumerate(shared))))
    counts = []
    for p,q in menu:
        d = [max(pi-qi,0)/S for pi,qi in zip(p,q)]
        u = [max(qi-pi,0)/S for pi,qi in zip(p,q)]
        m = sum(d)
        assert sum(p)==sum(q)==1 and m==sum(u)
        assert m==(0 if len(p)==1 else 1)
        assert all(not di or pi==A for pi,di in zip(p,d))
        assert all(not ui or pi==B for pi,ui in zip(p,u))
        c = [(pi-A*di-B*ui)/(1-(A+B)*m) for pi,di,ui in zip(p,d,u)]
        assert min(c)>=0 and sum(c)==1
        counts.append([str(m),[str(t) for t in d],[str(t) for t in u]])
    # For every pair of same-Born menu rows reconstruct greedy same-mark
    # matching groupwise from the target law. Verify capacities and full overlap.
    r = F("52.36218270265475")/10**6
    checks=0
    for (p,q),(p2,q2) in product(menu,repeat=2):
        if p!=p2:
            continue
        def masses(q):
            d = [max(pi-qi,0)/S for pi,qi in zip(p,q)]
            u = [max(qi-pi,0)/S for pi,qi in zip(p,q)]
            m = sum(d)
            c = [(pi-A*di-B*ui)/(1-(A+B)*m) for pi,di,ui in zip(p,d,u)]
            return d,u,[( (A-r)*(di+(1-m)*ci), (B+r)*(ui+(1-m)*ci), (1-A-B)*ci)
                        for di,ui,ci in zip(d,u,c)]
        d,u,lrows=masses(q)
        d2,u2,rrows=masses(q2)
        table=[[F(0)]*3 for _ in range(3)]
        for left,right in zip(lrows,rrows):
            l,rr=list(left),list(right)
            local=[[F(0)]*3 for _ in range(3)]
            for i in range(3):
                mass=min(l[i],rr[i])
                local[i][i]+=mass
                l[i]-=mass
                rr[i]-=mass
            for i,j in product(range(3),repeat=2):
                mass=min(l[i],rr[j])
                local[i][j]+=mass
                l[i]-=mass
                rr[j]-=mass
            assert all(sum(local[i])<=left[i] for i in range(3))
            assert all(sum(local[i][j] for i in range(3))<=right[j] for j in range(3))
            assert sum(map(sum,local))==min(sum(left),sum(right))
            for i,j in product(range(3),repeat=2):
                table[i][j]+=local[i][j]
        dd=sum(abs(a-b) for a,b in zip(d,d2))/2
        du=sum(abs(a-b) for a,b in zip(u,u2))/2
        expected=[[(A-r)*(1-dd),F(0),(A-r)*dd],
                  [F(0),(B+r)*(1-du),B*du],
                  [(A-r)*dd,B*du,1-A-B-A*dd-B*du]]
        assert table==expected,(table,expected)
        assert sum(map(sum,table))==1-r*(dd+du)
        checks+=1
    assert checks==18
    return {"dyadic_routing":str(routing),"menu":counts,"same_Born_pair_checks":checks}

def replay(ppm, refined=True):
    assert LOWER <= ppm <= UPPER
    r = ppm/10**6
    pre,end = prior["source_rows"](A,r),prior["source_rows"](B,r)
    x,y=pre[0][0]/pre[1][0],pre[0][1]/pre[1][1]
    theta=x**27*y**19
    assert y**7<theta<y**8
    charge,h,digest=charge_dp(r,theta,x,y,refined)
    (pt,rt,pz,rz),cells,ties,hashes=prior["count_tail"](277,2,pre,end,theta,(27,19))
    assert pz==theta*rz and pz>0
    # Combine the signed slack with the same strict source tail. The charge
    # includes the factor 1/2 from averaging the two fixtures.
    gap=L-pt-theta*(TAU-rt)
    excess=(gap+charge)/theta
    return {"ppm":str(ppm),"raw_radius":str(r),
            "improvement_ppm":str(UPPER-ppm),
            "R157_improvement_multiple_floor":((UPPER-ppm)*10**21/3249).__floor__(),
            "refined_high_low_support":refined,
            "likelihood_score_base":str(h),
            "dp_grid":GRID,"dp_table_sha256":digest,
            "charge":str(charge),"charge_grid_1e80":floor_ceiling(charge),
            "source_gap_grid_1e80":floor_ceiling(gap),
            "risk_excess_grid_1e80":floor_ceiling(excess),
            "risk_floor_grid_1e80":floor_ceiling(TAU+excess)[0],
            "certifies":excess>0,"strict_cells":cells,"tie_cells":ties,
            "tail_integer_sha256":hashes}

def main():
    assert prior["check_geometry"]()==F(8,125)
    prior["self_check_tail"]()
    menu=check_conditional_mark_rows()
    results = []
    for arg in sys.argv[1:] or DEFAULT_PROBES:
        ppm, sep, mode = arg.partition(":")
        if sep and mode != "generic":
            raise SystemExit(f"Unknown probe mode {mode!r}. Use ppm or ppm:generic.")
        out=replay(F(ppm),mode!="generic")
        results.append(out)
        print(json.dumps(out,sort_keys=True),flush=True)
    if len(sys.argv) == 1:
        assert [result["certifies"] for result in results] == [True, False, True]
    print(json.dumps({"prefix_steps":277,"terminal_steps":2,"score_grid":[LO,HI],
                      "donor_score":-DONOR,"recipient_score":UNIT,
                      "geometry_pairs":200,"prefix_menu":menu,"results":results},sort_keys=True))

if __name__=="__main__":
    main()
