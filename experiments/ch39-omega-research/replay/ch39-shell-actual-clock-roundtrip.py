"""Perturb exact return data at the actual crossing and enclose its recovered clock."""
from pathlib import Path
import argparse
import json
from runpy import run_path
from flint import arb, acb, arb_mat, ctx

HERE = Path(__file__).resolve().parent


def replay(source):
    model = run_path(str(source/'ch39-arc-relative-determinant.py'))
    ctx.prec = 192
    ref = json.loads((source/'ch39-outer-actual-zero-exact-gauge.json').read_bytes())
    rec = ref['actual_zeros']['2852211511']['arithmetic']
    assert rec['strip_counts'] == [2852211510,2852211511]
    lo,hi = [arb(str(m))*arb(2)**e for m,e in rec['height_dyadics']]
    h=lo.union(hi)
    ph=model['phases'](h)
    W=model['matrix'](0,ph)
    # All entries of -M off the diagonal are the original positively weighted hops.
    W=-W
    for i in range(19):
        W[i,i]=0
    raw=W*W*W
    sites=(11,14,6,0,9)
    charges=((1,0),(0,1),(1,-1))
    roots=(acb(1),acb(0,1),acb(-1),acb(0,-1))
    # Discrete Fourier projection independently reconstructs the triangle coefficients.
    C={i:[acb(0) for _ in charges] for i in sites}
    constant={i:arb(0) for i in sites}
    for j,U in enumerate(roots):
        for k,V in enumerate(roots):
            sample=-model['matrix'](0,{724:U,804:V})
            for index in range(19):
                sample[index,index]=0
            cubes=sample*sample*sample
            for i in sites:
                value=cubes[i,i].real/16
                constant[i]+=value
                for col,(a,b) in enumerate(charges):
                    C[i][col]+=value*roots[(-a*j-b*k)%4]
    E=arb_mat([[v.real for v in C[i]] for i in sites[:3]])
    def infer(epsilon):
        err=arb(epsilon)
        y={i:(raw[i,i].real+(-err).union(err)-constant[i])/2 for i in sites}
        even=E.solve(arb_mat([[y[i]] for i in sites[:3]]))
        X,Y,Z=[even[j,0] for j in range(3)]
        L={i:sum(v.real*j for v,j in zip(C[i],(X,Y,Z)))-y[i] for i in sites[3:]}
        P,Q,R=[v.imag for v in C[0]]
        M,N,_=[v.imag for v in C[9]]
        matrix=arb_mat([[P+R*Y,Q-R*X],[M,N]])
        odd=matrix.solve(arb_mat([[L[0]],[L[9]]]))
        a,b=odd[0,0],odd[1,0]
        imag=a*Y-X*b
        recovered=acb(Z,imag)
        truth=ph[724]/ph[804]
        assert recovered.contains(truth)
        assert all(raw[i,i].imag.contains(0) for i in sites)
        assert Z>0
        nanoturns=arb.atan2(imag,Z)*10**9/(2*arb.pi())
        assert nanoturns>0
        return dict(independent_absolute_error=epsilon,
                    lower_nanoturns=nanoturns.lower().str(16),
                    upper_nanoturns=nanoturns.upper().str(16))
    truth=ph[724]/ph[804]
    bounds=[infer(err) for err in ('1e-12','1e-14','1e-16','1e-17')]
    fine=bounds[-1]
    assert arb(fine['lower_nanoturns'])>arb('93.405') and arb(fine['upper_nanoturns'])<arb('93.423')
    return dict(ordinal=2852211511,absolute_moment_errors=bounds,
                site_moments={str(i):raw[i,i].real.str(20) for i in sites},
                true_difference_nanoturns=(truth.arg()*10**9/(2*arb.pi())).str(17),
                contains_direct_clock=True,certified_positive_orientation=True)

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source',type=Path,default=HERE)
    print(json.dumps(replay(cli.parse_args().source),indent=2))
