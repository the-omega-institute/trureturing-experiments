"""Independent interval-Abel bounds for the omitted signed cutoff difference.

Python >=3.12 and python-flint 0.8.0. Reuses R563 block estimates;
this is finite budget evaluation conditional on written mathematics.
"""
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
from independent_checks import discrepancy,ab

assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def main():
    ctx.prec=1536;inp=ROOT/'r519/input.json';d=json.loads(inp.read_text())
    c2,c3=discrepancy(int(d['A']),int(d['S']),2**408)
    a=abs(arb(int(d['a_num']))/int(d['a_den']));n0=arb(2**400+1)
    rows=[]
    for j in (-24720,-24700,-24690,-24680,-24670,-24660,-24420):
        t=(arb(j)/90).exp();assert n0*t>=3
        v=(ab(c2)+a*ab(c3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
        rows.append({'split':j,'nodes':j+25001,'n0t':(n0*t).str(100,more=True),
            'omitted_interval_cutoff_bound':v.str(120,more=True),
            'direct_shifted_block_refinement_half_bound':(v/2).str(120,more=True)})
    out={'scope':'independent discrepancy/finite Abel omitted signed cutoff budget; not Lean',
        'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'discrepancy_implementation_sha256':hashlib.sha256((HERE/'independent_checks.py').read_bytes()).hexdigest(),
        'input_sha256':hashlib.sha256(inp.read_bytes()).hexdigest(),
        'C2':str(c2),'C3':str(c3),'rows':rows,
        'interval_prefix_bound_used':'2*C_r(Knew) from two actual origin prefixes',
        'phase':'unchanged actual rational orbit; no independent phase replacement',
        'complete_old_and_new_source_errors_still_due':True}
    (HERE/'abel_omission.json').write_text(json.dumps(out,indent=2)+'\n')
    for row in rows:print(json.dumps(row),flush=True)
if __name__=='__main__':main()
