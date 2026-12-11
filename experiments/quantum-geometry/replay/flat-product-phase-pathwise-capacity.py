"""Exact finite certificates for partial common histories of 279 reports."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import factorial
from pathlib import Path
from runpy import run_path
import json
import subprocess
import sys

assert __debug__
sys.set_int_max_str_digits(0)
HERE = Path(__file__).resolve().parent
PRIOR = HERE / "flat-product-phase-common-word.py"
assert sha256(PRIOR.read_bytes()).hexdigest() == "6a82a68fe87a5c557b1eae7a3b294986deb388ed5db9f6a9fcbf25a2e94fe0d0"
prior = run_path(str(PRIOR))
A,B,S,L,TAU = (prior[key] for key in ("A","B","S","L","TAU"))
GRID, DEN = 10**30, 10**12
LO, HI = -42, 70

def early_rows(a,b,n):
    for dd,du in product(range(2), repeat=2):
        yield (a*(1-dd),b*(1-du),n-A*dd-B*du,a*dd,B*du,a*dd,B*du)

def suffix_values(score_table, end_cells, theta, overlap):
    """Integrate exact capacities of the terminal count strata."""
    excess_masses = []
    for score in score_table:
        by_likelihood = sorted((score*l,p) for l,p in end_cells)
        tails = []
        for threshold,p in by_likelihood:
            if threshold < theta:
                tails.append((threshold,p))
        excess_masses.append(tails)
    base = []
    for left in excess_masses:
        row = []
        for right in excess_masses:
            breaks = sorted(left+right)
            prev, covered, val = F(0), overlap-2, F(0)
            for threshold,mass in breaks:
                val += (threshold-prev)*max(F(0),covered)
                prev = threshold
                covered += mass
            val += (theta-prev)*max(F(0),covered)
            row.append(int(val*GRID))
        base.append(row)
    return base

def replay(ppm, bounds):
    r = ppm/10**6
    pre,end=prior["source_rows"](A,r),prior["source_rows"](B,r)
    x,y=pre[0][0]/pre[1][0],pre[0][1]/pre[1][1]
    z=end[0][0]/end[1][0]
    a,b,n=pre[1]
    theta=x**27*y**19
    h=1+F(((y-1)*10**40/7).__ceil__(),10**40)
    assert x*h**3<=1 and h**7>=y and h>1
    beta=1-F(8,125)-2*r
    end_cells=[]
    for d,u in product(range(3),repeat=2):
        if d+u<=2:
            k=2-d-u
            multiplicity=2//(factorial(d)*factorial(u)*factorial(k))
            end_cells.append((z**d*y**u,multiplicity*end[1][0]**d*end[1][1]**u*end[1][2]**k))
    assert len(end_cells)==6 and sum(p for _,p in end_cells)==1
    suffix=suffix_values([h**i for i in range(LO,HI+1)],end_cells,theta,beta**2)
    assert all(suffix[i][j]==suffix[j][i] for i in range(len(suffix)) for j in range(len(suffix)))
    kernel=[tuple(int(k*DEN) for k in row) for row in early_rows(a,b,n)]
    prefix = tuple(int(k*DEN) for k in (a,b,n))
    dp={}
    for bound in bounds:
        data=[*kernel,prefix,(bound,LO,HI,277),*suffix]
        inp="\n".join(" ".join(map(str,row)) for row in data)+"\n"
        calc=subprocess.run([str(HERE/"flat-product-phase-pathwise-capacity")],input=inp,text=True,capture_output=True,check=False)
        assert calc.returncode==0,calc.stderr
        dp[bound]=(int(calc.stdout),calc.returncode)
    (pt,rt,pz,rz),cells,ties,hashes=prior["count_tail"](277,2,pre,end,theta,(27,19))
    assert pz==theta*rz and cells==153923
    gap=L-pt-theta*(TAU-rt)
    return {
        "ppm": str(ppm),
        "raw_radius":str(r),
        "tables": {
            str(k): {
                "coupling_cpp_exit":exit_code,
                "two_arm_payoff_numerator_over_1e30":v,
                "risk_excess_grid_1e30":prior["floor_ceiling"]((gap+F(v,2*GRID))/theta,GRID),
                "strict":gap+F(v,2*GRID)>0,
            } for k,(v,exit_code) in dp.items()
        },
        "uncorrected_risk_excess_grid_1e30":prior["floor_ceiling"](gap/theta,GRID),
        "likelihood_theta_grid_1e30":prior["floor_ceiling"](theta,GRID),
        "tail_hashes":hashes,
        "strict_cells":cells,
        "tie_counts":ties,
    }

if __name__=="__main__":
    assert prior["check_geometry"]()==F(8,125)
    prior["self_check_tail"]()
    bounds=list(map(int,sys.argv[1].split(",")))
    for s in sys.argv[2:]:
        print(json.dumps(replay(F(s),bounds),sort_keys=True),flush=True)
