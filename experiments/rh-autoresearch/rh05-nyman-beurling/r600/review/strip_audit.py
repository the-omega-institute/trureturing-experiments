"""Independent strip-width and exact interlacing checks for literal source.

Finite directed checks support, but do not replace, the written contour
argument. This program reads no other R600 producer or result.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()
def ck(ok, key):
    assert ok, key
    COUNT[key] += 1
def b(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def b2(q):
    q -= q.numerator//q.denominator
    return q*q-q+Q(1, 6)
def b3(q):
    q -= q.numerator//q.denominator
    return q**3-Q(3, 2)*q*q+q/2
def st(x): return x.str(100, more=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    ctx.prec = 512
    # Bounds for the coefficient L1 norm. The strict rational zeta bounds
    # can be obtained from their first terms and decreasing integral tails.
    z2_head = sum((Q(1, n*n) for n in range(1, 11)), Q(0))
    z3_head = sum((Q(1, n**3) for n in range(1, 5)), Q(0))
    ck(z2_head+Q(1, 10) < Q(5, 3), 'zeta2_integral_tail_below_five_thirds')
    ck(z3_head+Q(1, 32) < Q(5, 4), 'zeta3_integral_tail_below_five_fourths')
    ck(Q(5, 18)+Q(5, 96) < Q(1, 3), 'uniform_coefficient_L1_below_one_third')
    for n in range(1001):
        x = Q(n, 1000)
        ck(abs(b2(x)) <= Q(1, 6), 'B2_finite_fixtures')
        ck(abs(b3(x)) <= Q(1, 8), 'B3_finite_fixtures')
    # Exact algebraic tests: old adaptive even sum A differs from ideal
    # even E by epsilon. Half-step sum = (E+O)/2, not A+O/2.
    for M in range(1, 7):
        for R in range(0, 6):
            nodes = {k:Q((k*k+3*k+7)*(k-2), 137) for k in range(-2*M, 2*R+1)}
            h = Q(1, 90)
            even = h*sum((nodes[2*j] for j in range(-M, R+1)), Q(0))
            odd = h*sum((nodes[2*j+1] for j in range(-M, R)), Q(0))
            fine = h/2*sum(nodes.values(), Q(0))
            ck(fine == (even+odd)/2, 'exact_interlace_identity')
            eps = Q(M-R, 1001)
            adaptive = even+eps
            ck((adaptive+odd)/2-fine == eps/2, 'adaptive_even_error_halved_exactly')
            ck(len(range(-2*M+1, 2*R, 2)) == M+R, 'exact_odd_node_count')
    # Direct finite-cutoff fixtures check the strip normalization including
    # both boundaries (factor 2) and the one-half in the source definition.
    fixtures = 0
    for A, S in ((1, 3), (2, 5), (3, 7), (8, 13)):
        for K in (1, 3, 9):
            for aq in (Q(-1), Q(0), Q(1)):
                coeff = [(n, Q(n)*b2(Q(n*A, S))-aq*b3(Q(n*A, S))/3)
                         for n in range(1, K+1)]
                norm = sum((abs(c)/n**3 for n,c in coeff), Q(0))
                ck(norm < Q(1, 3), 'finite_L1_bound')
                exact = sum((b(c)/n**3 for n,c in coeff), arb(0))
                for hq in (Q(1), Q(1, 2), Q(1, 3)):
                    h, d = b(hq), arb.pi()/3
                    M, R = 100, 12
                    grid = arb(0)
                    for j in range(-M, R+1):
                        t = (j*h).exp()
                        grid += h*t**3/2*sum((b(c)*(-n*t).exp() for n,c in coeff), arb(0))
                    cap = b(sum((abs(c) for n,c in coeff), Q(0)))
                    left = cap*h*(-3*M*h).exp()/(2*(3*h).expm1())
                    T = (R*h).exp()
                    right = cap*(-T).exp()*(T*T+2*T+2)/2
                    strip = 2*b(norm)/(d.cos()**3*((2*arb.pi()*d/h).exp()-1))
                    ck(abs(exact-grid) < strip+left+right, 'direct_finite_trapezoid_with_tail_check')
                    fixtures += 1
    h = arb(1)/90
    widths = {'pi_over_three':arb.pi()/3,
              'two_pi_over_five':2*arb.pi()/5,
              'five_pi_over_twelve':5*arb.pi()/12,
              'four_pi_over_nine':4*arb.pi()/9,
              'near_boundary':arb.pi()/2-h/(2*arb.pi())}
    bounds = {}
    for name,d in widths.items():
        ck(0 < d < arb.pi()/2, 'strict_valid_strip')
        bounds[name] = 2/(3*d.cos()**3*((2*arb.pi()*d/h).exp()-1))
    ck(bounds['two_pi_over_five'] < arb('1e-306'), 'unchanged_grid_disc_below_1e_minus_306')
    ck(bounds['four_pi_over_nine'] < arb('1e-340'), 'wider_fixed_strip_below_1e_minus_340')
    old_path = ROOT/'r597/refined_source.json'
    old = json.loads(old_path.read_text())
    errors = {k:arb(v) for k,v in old['error_components'].items()}
    retained = sum((v.upper() for k,v in errors.items() if k != 'discretization'), arb(0))
    new_analytic = retained+bounds['two_pi_over_five'].upper()
    ck(len(errors)==9, 'all_nine_old_debits_seen')
    ck(new_analytic < arb('2.914265e-257'), 'new_analytic_radius_under_2p914265e_minus_257')
    result = {'scope':'independent written contour/interlace audit, finite supporting checks; not Lean',
              'program_sha256':sha(Path(__file__)),
              'retained_r597_sha256':sha(old_path),
              'coefficient_L1_bound':'sum |c_n|/n^3 < 1/3 for |a|<=1, every finite K or infinity',
              'strip_formula':'2/[3*cos(d)^3*(exp(2*pi*d/h)-1)]',
              'interlace_formula':'F=(E+O)/2; adaptive epsilon contributes epsilon/2',
              'old_grid':'h=1/90,M=26800,R=580',
              'old_odd_node_count':27380,
              'new_nodes_needed_for_strip_only':0,
              'bound_by_width':{k:st(v) for k,v in bounds.items()},
              'retained_all_non_discretization_debits':{k:st(v) for k,v in errors.items() if k!='discretization'},
              'new_analytic_radius':st(new_analytic),
              'direct_fixtures':fixtures,
              'contour_proof':'For each Fourier frequency shift the horizontal contour toward its decaying side by d. Each boundary L1 norm is at most A/cos(d)^3. Sum the two geometric Fourier tails. Decay and normal convergence hold for every d<pi/2, uniformly in finite K, and pass to infinite K by absolute coefficient L1 summability.',
              'physical_output_read':False,
              'owner_r600_output_read':False,
              'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'strip_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'total_assertions':result['total_assertions'],'new_analytic_radius':result['new_analytic_radius'],
                      'bound_two_pi_over_five':result['bound_by_width']['two_pi_over_five']},indent=2))

if __name__=='__main__': main()
