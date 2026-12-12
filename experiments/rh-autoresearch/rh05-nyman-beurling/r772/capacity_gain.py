"""Capacity-aware disjoint residual envelopes for the acquired two-moment cut.

Exact rational arithmetic, a short threshold dual certificate, finite controls,
and the original (3K,7K/2,4K) two extrema. No new arithmetic/log-grid acquisition,
Lean acceptance, universal-prefix proof, or physical realization is supplied.
Requires Python 3.12 and python-flint; run with -B.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(200000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CHECKS = Counter()

def ck(v, label):
    assert v, label
    CHECKS[label] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def weight(a, i):
    x = a+1+i
    return Q(1, x*x)-Q(1, (x+1)**2)
def isum(lo, hi): return Q((lo+hi)*(hi-lo+1), 2) if lo <= hi else Q(0)
def resource(lo, hi, b):
    if lo > hi: return Q(0)
    u, v = min(hi, b-1), max(lo, b+1)
    return ((u-lo+1)*b-isum(lo, u) if lo <= u else Q(0)) + \
           (isum(v, hi)-(hi-v+1)*b if v <= hi else Q(0))

def sigma(a, j, k, i):
    return weight(a,i)-weight(a,j)-(i-j)*(weight(a,k)-weight(a,j))/(k-j)

def cost_sum(a, j, k, lo, hi):
    def signed(p, q):
        if p > q: return Q(0)
        n = q-p+1
        dsum = Q(1, (a+1+p)**2)-Q(1, (a+2+q)**2)
        return dsum-n*weight(a,j)-(isum(p,q)-n*j)*(weight(a,k)-weight(a,j))/(k-j)
    # Zero residual at j,k is harmless. These three disjoint pieces have
    # positive, negative, positive signed residuals respectively.
    return signed(lo,min(hi,j-1))-signed(max(lo,j),min(hi,k)) + signed(max(lo,k+1),hi)

def envelope(a, r, j, k, s, side, target):
    assert 0 <= j < s <= k < r and side in ('left','right')
    b = j if side == 'left' else k
    size = s if side == 'left' else r-s
    def interval(h): return (s-h,s-1) if side == 'left' else (s,s+h-1)
    def cap(h): return resource(*interval(h),b)
    total = cap(size)
    assert 0 <= target <= total
    if target == 0:
        return Q(0), {'target':'0','total_capacity':str(total),'filled_raw_count':'0',
                       'pivot':None,'pivot_fraction':'0','prefix_resource':'0','prefix_cost':'0'}
    lo, hi = 0, size
    steps = 0
    while lo < hi:
        mid = (lo+hi)//2
        if cap(mid) < target: lo = mid+1
        else: hi = mid
        steps += 1
    h = lo
    p = s-h if side == 'left' else s+h-1
    base = cap(h-1)
    energy = cost_sum(a,j,k,*interval(h-1))
    t, e = abs(p-b), abs(sigma(a,j,k,p))
    ck(t > 0 and base < target <= base+t, 'exact_pivot_resource_bracket')
    fraction = (target-base)/t
    val = energy+e*fraction
    ck(0 < fraction <= 1, 'fractional_site_within_actual_unit_capacity')
    return val, {'target':str(target),'total_capacity':str(total),
         'filled_raw_count':str(h-1),'pivot':str(p),'pivot_fraction':str(fraction),
         'prefix_resource':str(base),'prefix_cost':str(energy),
         'pivot_resource':str(t),'pivot_cost':str(e),'threshold_ratio':str(e/t),
         'binary_search_steps':steps}

def brute_side(d, j, k, s, side, target):
    chord = (d[k]-d[j])/(k-j)
    inds = [i for i in (range(s) if side == 'left' else range(s,len(d)))
            if i != (j if side == 'left' else k)]
    b = j if side == 'left' else k
    entries = sorted((abs(d[i]-d[j]-(i-j)*chord)/abs(i-b), abs(i-b), i) for i in inds)
    rem, ans = target, Q(0)
    used = {}
    for rho,t,i in entries:
        take = min(rem,Q(t))
        ans += rho*take
        used[i] = take/t
        rem -= take
    assert rem == 0
    return ans, used

def signed_prefix(lo, hi, j, k):
    """Nonboundary signed mass and first moment of a fully occupied range."""
    mass, first = Q(0), Q(0)
    for p,q,sign in ((lo,min(hi,j-1),1),
                     (max(lo,j+1),min(hi,k-1),-1),
                     (max(lo,k+1),hi,1)):
        if p <= q:
            mass += sign*(q-p+1)
            first += sign*isum(p,q)
    return mass,first

def greedy_signed_moments(rec, j, k, s, side):
    if rec['pivot'] is None: return Q(0),Q(0)
    p = int(rec['pivot']); frac = Q(rec['pivot_fraction'])
    lo,hi = (p+1,s-1) if side == 'left' else (s,p-1)
    mass,first = signed_prefix(lo,hi,j,k)
    sign = -1 if j < p < k else 1
    return mass+sign*frac,first+sign*p*frac

def forced_boundaries(j,k,mass,first):
    return (first-k*mass)/(k-j),(j*mass-first)/(k-j)

def finite_controls():
    # Verify O(1) contiguous sums on both sides of both chord endpoints,
    # and exact greedy resource/cost including saturated and empty sides.
    for a in (Q(0),Q(1,3),Q(4)):
      for r in range(2,10):
       for j,k in combinations(range(r),2):
        for lo in range(r):
         for hi in range(lo,r):
          ck(cost_sum(a,j,k,lo,hi) == sum((abs(sigma(a,j,k,i)) for i in range(lo,hi+1)),Q(0)),
             'closed_form_cost_equals_all_index_sum')
          for b in (j,k):
           ck(resource(lo,hi,b) == sum(abs(i-b) for i in range(lo,hi+1)),
              'closed_form_resource_equals_all_index_sum')
        for s in range(j+1,k+1):
         for side in ('left','right'):
          b = j if side == 'left' else k
          inds = list(range(s)) if side == 'left' else list(range(s,r))
          total = sum(abs(i-b) for i in inds)
          for h in range(5):
           target = Q(h*total,4)
           val,rec = envelope(a,r,j,k,s,side,target)
           brute, used = brute_side([weight(a,i) for i in range(r)],j,k,s,side,target)
           ck(val == brute, 'contiguous_threshold_equals_sorted_knapsack')
           nonzero = [i for i in inds if i != b]
           nearest = min((abs(sigma(a,j,k,i))/abs(i-b) for i in nonzero), default=Q(0))
           ck(val >= nearest*target, 'capacity_envelope_dominates_secant')
           if nonzero and target > abs((max(nonzero) if side == 'left' else min(nonzero))-b) and len(nonzero)>1:
            ck(val > nearest*target, 'exceeded_first_site_capacity_gives_strict_gain')
    spec = spec_from_file_location('parent_two_moment', ROOT/'r765/two_moment_envelope.py')
    mod = module_from_spec(spec); spec.loader.exec_module(mod)
    for r in range(2,7):
     for yy in product((Q(0),Q(1,2),Q(1)),repeat=r):
      t, z = sum(yy,Q(0)), sum((i*v for i,v in enumerate(yy)),Q(0))
      val,rec,_ = mod.minimize(0,r,t,z)
      if rec is None:
       ck(t in (0,r), 'saturated_fiber_no_chord_required')
       continue
      j,m,gamma,beta = rec; k = j+m+1
      star = [Q(j<i<k) for i in range(r)]
      star[j],star[k] = gamma,beta
      v = [y-u for y,u in zip(yy,star)]
      gap = sum((weight(0,i)*v[i] for i in range(r)),Q(0))
      ck(sum(v) == sum(i*v[i] for i in range(r)) == 0, 'conserved_common_moments')
      for s in range(j+1,k+1):
       A = sum(((i-j)*v[i] for i in range(s)),Q(0))
       B = sum(((i-k)*v[i] for i in range(s,r)),Q(0))
       ck(A <= 0 <= B, 'original_disjoint_signed_residuals')
       fl,_ = envelope(0,r,j,k,s,'left',-A)
       fr,_ = envelope(0,r,j,k,s,'right',B)
       cert = fl+fr
       tm = sum(yy[:s],Q(0)); zm = sum((i*yy[i] for i in range(s)),Q(0))
       lv = mod.minimize(0,s,tm,zm)[0]
       rv = mod.minimize(s,r-s,t-tm,z-zm-s*(t-tm))[0]
       ck(gap >= lv+rv-val >= cert >= 0, 'sample_child_optimum_capacity_order')
       _,wl = brute_side([weight(0,i) for i in range(r)],j,k,s,'left',-A)
       _,wr = brute_side([weight(0,i) for i in range(r)],j,k,s,'right',B)
       zgreedy = {i:(-w if j < i < k else w) for i,w in (wl|wr).items()}
       gm=sum(zgreedy.values(),Q(0)); gp=sum((i*w for i,w in zgreedy.items()),Q(0))
       vj,vk=forced_boundaries(j,k,gm,gp)
       feasible=(-star[j] <= vj <= 1-star[j] and -star[k] <= vk <= 1-star[k])
       ck((lv+rv-val == cert) == feasible,
          'common_fiber_equality_iff_forced_boundary_capacities')
       # Threshold dual proof is checked on the actual w, on each side.
       for side,T in (('left',-A),('right',B)):
        f,rr = envelope(0,r,j,k,s,side,T)
        inds = range(s) if side == 'left' else range(s,r)
        b = j if side == 'left' else k
        energy = sum((abs(sigma(0,j,k,i))*abs(v[i]) for i in inds),Q(0))
        ck(energy >= f, 'actual_disjoint_energy_above_envelope')
        if T:
         rho = Q(rr['threshold_ratio'])
         dual = rho*T+sum((min(Q(0),abs(sigma(0,j,k,i))-rho*abs(i-b)) for i in inds),Q(0))
         ck(dual == f, 'threshold_finite_sum_dual_exact')
         for i in inds:
          c = abs(sigma(0,j,k,i))-rho*abs(i-b)
          ck(c*abs(v[i]) >= min(Q(0),c), 'site_dual_comparison')
       for C in (Q(1,3),Q(2)):
        a0,b0 = -2*C*A,2*C*B
        ck(2*C*cert == 2*C*(envelope(0,r,j,k,s,'left',a0/(2*C))[0]+
                                            envelope(0,r,j,k,s,'right',b0/(2*C))[0]),
           'original_scaling_keeps_target_inside_nonlinear_envelope')

def huge_controls():
    source = ROOT/'r770/subdivide_7k2.json'
    data = json.loads(source.read_text())
    previous = json.loads((ROOT/'r771/secant_gain.json').read_text())
    a,r,s = 3*2**496,2**496,2**495
    C = Q(data['local_budget']['C2'])
    rows=[]
    for row,old in zip(data['coarse_extremizer_mismatches'],previous['rows']):
        ck(row['kind'] == old['kind'], 'same_original_extremizer')
        j,k = int(row['j']),int(row['k'])
        ds = Q(row['actual_left_sum'])-Q(row['coarse_left_sum'])
        dp = Q(row['actual_left_first'])-Q(row['coarse_left_first'])-(a+1)*ds
        if row['kind'] == 'maximum': ds,dp = -ds,-dp
        A,B = dp-j*ds,k*ds-dp
        ck(A < 0 < B, 'complement_preserves_signed_residual_identities')
        fl,left = envelope(a,r,j,k,s,'left',-A/(2*C))
        fr,right = envelope(a,r,j,k,s,'right',B/(2*C))
        cert = 2*C*(fl+fr)
        secant,gain = Q(old['secant_bound']),Q(row['actual_gain'])
        ck(0 < secant < cert <= gain, 'original_capacity_improves_secant_below_actual_gain')
        pl,pr=int(left['pivot']),int(right['pivot'])
        ck(0 <= pl < s <= pr < r and pl != j and pr != k,
           'original_pivots_in_actual_sides_skip_chord_endpoints')
        ck((pl < j and pr > k) if row['kind']=='minimum' else (j < pl and pr < k),
           'minimum_crosses_chord_endpoints_maximum_stays_interior')
        ml,ql=greedy_signed_moments(left,j,k,s,'left')
        mr,qr=greedy_signed_moments(right,j,k,s,'right')
        vj,vk=forced_boundaries(j,k,ml+mr,ql+qr)
        ck(vj > 1 and vk > 1, 'original_joint_greedy_violates_boundary_unit_capacities')
        rows.append({'kind':row['kind'],'j':str(j),'k':str(k),'s':str(s),'C':str(C),
          'deltaS':str(ds),'deltaP':str(dp),'A':str(A),'B':str(B),
          'left':left,'right':right,'left_envelope':str(fl),'right_envelope':str(fr),
          'forced_vj':str(vj),'forced_vk':str(vk),
          'joint_box_fiber_attainable':False,
          'capacity_bound':str(cert),'secant_bound':str(secant),'actual_gain':str(gain),
          'capacity_to_actual_ratio':str(cert/gain),'capacity_to_secant_ratio':str(cert/secant),
          'certified_additional_gain':str(cert-secant)})
    ck(len(data['cutoffs']) == 18 and len(data['blocks']) == 17 and len(data['all_twenty_original_components']) == 20,
       'complete_original_input_retained')
    result = {'scope':__doc__,'source_sha256':sha(Path(__file__)),
      'dependency_sha256':{'r770/subdivide_7k2.json':sha(source),
          'r771/secant_gain.json':sha(ROOT/'r771/secant_gain.json'),
          'r765/two_moment_envelope.py':sha(ROOT/'r765/two_moment_envelope.py')},
      'rows':rows,'new_cutoffs':0,'new_log_grid_nodes':0,
      'inherited_complete_32K_interval':data['intersection_bounds_exact'],
      'inherited_complete_32K_radius':data['intersection_radius_exact'],
      'inherited_conditional_band':data['conditional_target_band'],
      'inherited_literal_N':data['literal_N'],
      'complete_interval_improvement_claimed':False,'joint_relaxation_attainability_claimed':False,
      'universal_prefix_validity_verified':False,'physical_realization_verified':False,
      'fresh_supplier_to_current_Lean_linkage_verified':False,'Lean_acceptance_claimed':False,
      'original_pair_excluded':False,'checks':dict(CHECKS),'total_checks':sum(CHECKS.values())}
    dest=HERE/'capacity_gain.json'; dest.write_text(json.dumps(result,indent=2)+'\n')
    ctx.prec=256
    def aa(v):
        q=Q(v); return arb(q.numerator)/q.denominator
    for row in rows:
        print(row['kind'],'BOUND',aa(row['capacity_bound']).str(40),
              'GAIN_PERCENT',(100*aa(row['capacity_to_actual_ratio'])).str(40),
              'SECANT_RATIO',aa(row['capacity_to_secant_ratio']).str(40),flush=True)
        print('PIVOTS/K', (aa(row['left']['pivot'])/2**496).str(30),
              (aa(row['right']['pivot'])/2**496).str(30),flush=True)
    print('CHECKS',result['total_checks'],'SOURCE_SHA256',sha(Path(__file__)),
          'RESULT_SHA256',sha(dest),flush=True)

if __name__ == '__main__':
    finite_controls()
    huge_controls()
