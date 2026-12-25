"""Verify the retained first-square four-sector phase envelopes with exact arithmetic.

Run from any directory; no native kernel or external executable is invoked.
The published certificate checks finite receipt arithmetic, not the original
5632-dimensional matrix production or a Lean proof.
"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
import argparse
import json
import time

D = 2**20
SCALE = 50**4 * D**8
EDGES = tuple(combinations(range(4), 2))
SOURCE_SHA256 = "515cc72cc73a2282a6c1ecd63d2c04d840eae5b5e124b4377fb0c7161993c673"
checks = 0

def require(condition, label):
    global checks
    checks += 1
    if not condition:
        raise AssertionError(label)

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def chord(re, im):
    x, y = sorted((abs(re), abs(im)), reverse=True)
    if 12*y <= 5*x:
        return 2*x + (2*y+4)//5
    if 4*y <= 3*x:
        return (7*x+4*y+3)//4
    return (53*x+46*y+34)//35

def mul(x, y):
    a, b = x
    c, d = y
    return (a*c-b*d, a*d+b*c)

def conj(x):
    return (x[0], -x[1])

def phase_loss_lower(t):
    # |exp(i arg(t))-1|^2 >= sin(arg(t))^2; opposite real phases
    # have loss exactly 4 and must not be silently treated as balanced.
    norm = t[0]*t[0]+t[1]*t[1]
    require(norm > 0, 'nonzero cycle product')
    return F(4) if t[1] == 0 and t[0] < 0 else F(t[1]*t[1], norm)

def minors(k, shift=0):
    a, d, f, b, c, e = k
    a, d, f = a-shift, d-shift, f-shift
    return (a, d, f, a*d-b*b, a*f-c*c, d*f-e*e,
            a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-d*c))

def full_matrix(k):
    a, d, f, b, c, e = k
    return [[a,b,c], [b,d,e], [c,e,f]]

def permutation_det(m):
    out = 0
    for p in permutations(range(len(m))):
        term = (-1)**sum(p[i] > p[j] for i in range(len(m))
                         for j in range(i+1, len(m)))
        for i in range(len(m)):
            term *= m[i][p[i]]
        out += term
    return out

def source_boxes(receipts):
    for rec in receipts:
        for sample, site in ((0,0), (4,511)):
            raw = rec['square_entries'][sample]
            z = [[tuple(map(int, raw[11*i+j])) for j in range(11)]
                 for i in range(11)]
            for i in range(11):
                require(z[i][i][1] == 0 and z[i][i][0] > 0, 'positive real diagonal')
                for j in range(11):
                    require(z[j][i] == conj(z[i][j]), 'retained block Hermitian')
            for sectors in combinations(range(11), 4):
                hs = [100*z[i][i][0] for i in sectors]
                edge_z = [z[sectors[i]][sectors[j]] for i,j in EDGES]
                ups = [chord(*v) for v in edge_z]
                los = [49*(v-1) for v in ups]
                for t, lo, up in zip(edge_z, los, ups):
                    norm2 = 4*(t[0]*t[0]+t[1]*t[1])
                    require(0 < lo <= 50*up, 'strictly positive source interval')
                    require(lo*lo <= 2500*norm2 <= 2500*up*up,
                            'actual source enclosed without radicals')
                a, d, h, u, w, zz = edge_z
                cycles = (mul(mul(a,u),conj(d)), mul(mul(a,w),conj(h)),
                          mul(mul(mul(a,w),conj(zz)),conj(d)))
                rho = sum((phase_loss_lower(t) for t in cycles), F())
                yield (rec['carrier'], site, sectors), hs, los, [50*v for v in ups], rho

def envelope(hs, lo, hi):
    h0,h1,h2,h3 = hs
    a,d,h,u,w,z = lo
    A,B,C,T = h3*a*d*u, h2*a*h*w, h1*d*h*z, h0*u*w*z
    a,d,h,u,w,z = hi
    P,Q,R = a*d*w*z, a*h*u*z, d*h*u*w
    return (A+T-2*Q-R, B-2*Q+C-R, C+T-2*Q-P, R, 2*Q-T, -C)

def main(source, output):
    start = time.monotonic()
    source_digest = digest(source)
    require(source_digest == SOURCE_SHA256, 'exact versioned original source')
    original = json.loads(source.read_text())
    require(original['status'] == 'complete' and original['native_exit_code'] == 0,
              'original first-square producer completed')
    require([r['carrier'] for r in original['receipts']] == list(range(1217,1233)),
              'all original carriers, in order')
    shift = SCALE//512
    require(512*shift == SCALE, 'exact integer shift')
    minima = [None]*7
    phase_min = None
    group_minima = {}
    stream = sha256()
    count = 0
    for key,hs,lo,hi,rho in source_boxes(original['receipts']):
        k = envelope(hs,lo,hi)
        ms = minors(k,shift)
        for i,n in enumerate(ms):
            require(n > 0, 'independent envelope has positive shifted principal minor')
            if minima[i] is None or n < minima[i]['value']:
                minima[i] = {'value':n,'source':key}
        m = full_matrix(k)
        for i in range(3):
            m[i][i] -= shift
        require(permutation_det(m) == ms[6], 'independent determinant permutation expansion')
        p0 = F(m[0][0])
        p1 = F(m[1][1])-F(m[0][1])**2/p0
        off = F(m[1][2])-F(m[0][1]*m[0][2])/p0
        p2 = F(m[2][2])-F(m[0][2])**2/p0-off**2/p1
        for pivot in (p0,p1,p2):
            require(pivot > 0, 'independent positive LDL pivot')
        require(rho > F(1,5000), 'actual source phase loss exceeds simple uniform floor')
        if phase_min is None or rho < phase_min['value']:
            phase_min = {'value':rho,'source':key}
        group = key[:2]
        bound = F(ms[6],sum(ms[3:6])*SCALE)
        if group not in group_minima or bound < group_minima[group]['bound']:
            group_minima[group] = dict(bound=bound,source=key,matrix=m,
                                      minors=ms,LDL=[str(p) for p in (p0,p1,p2)])
        stream.update((','.join(map(str,k))+'\n').encode())
        count += 1
    require(count == 10560, 'all endpoint four-sector source boxes')
    require(F(phase_min['value'],512) > F(1,2560000), 'strict physical determinant gap')
    require(digest(source) == source_digest, 'original source receipt unchanged')
    report = dict(status='pass',method='one independent seven-product envelope per source box',
                  boxes=count, matrices=count, shifted_principal_minors=7*count,
                  independent_LDL_pivots=3*count,checks=checks,
                  uniform_network_margin='1/512',actual_phase_loss_strict_lower='1/5000',
                  actual_determinant_gap_strict_lower='1/2560000',
                  phase_minimum={**phase_min,'value':str(phase_min['value'])},
                  shifted_minima=minima,
                  group_witnesses=[{'carrier':g[0],'endpoint':g[1],**record,
                                    'bound':str(record['bound'])}
                                   for g,record in sorted(group_minima.items())],
                  source_sha256=source_digest,envelope_matrix_stream_sha256=stream.hexdigest(),
                  verifier_sha256=digest(Path(__file__)),
                  lean_verified=False,independently_reviewed=False,native_kernel_reruns=0,
                  native_CM_improvement=False,seconds=time.monotonic()-start)
    if output is not None:
        output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:value for k,value in report.items() if k not in
                     ('group_witnesses','shifted_minima')},indent=2))

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path,
                        default=Path(__file__).resolve().parent.parent/'r307-square-certificates.json')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    main(args.source, args.output)
