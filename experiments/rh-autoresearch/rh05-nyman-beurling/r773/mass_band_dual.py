"""Exact two-multiplier residual duals on the acquired (3K,7K/2,4K) cut.

Uses already acquired moments and existing child optimizer; no new arithmetic
cutoff or log-grid node. Box dual equality is not arithmetic-orbit attainability,
Lean acceptance, universal prefix validity, or an original-root exclusion.
Requires Python3.12 and python-flint. Run with -B.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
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

def ck(ok, label):
    assert ok, label
    CHECKS[label] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj

opt = load('existing_two_moment_optimizer', 'r765/two_moment_envelope.py')
cap = load('existing_one_resource_envelope', 'r772/capacity_gain.py')
weight = opt.weight

def isum(lo, hi): return Q((lo+hi)*(hi-lo+1), 2) if lo <= hi else Q(0)
def dsum(a, lo, hi):
    return Q(1, (a+1+lo)**2)-Q(1, (a+2+hi)**2) if lo <= hi else Q(0)

class Profile:
    """A convex-weight optimizer, in common parent coordinates."""
    def __init__(self, a, lo, hi, mass, first):
        assert lo <= hi
        self.a, self.lo, self.hi = a, lo, hi
        self.mass, self.first = Q(mass), Q(first)
        self.value, rec, _ = opt.minimize(a+lo, hi-lo+1, mass, first-lo*mass)
        self.p = self.q = None
        if rec is not None:
            j, m, self.alpha, self.beta = rec
            self.p, self.q = lo+j, lo+j+m+1
            self.slope = (weight(a,self.q)-weight(a,self.p))/(self.q-self.p)
            self.intercept = weight(a,self.p)-self.p*self.slope
            self.mode = 'chord'
        elif lo == hi:
            self.slope, self.intercept, self.mode = Q(0), weight(a,lo), 'singleton'
        elif mass == 0:
            self.slope, self.intercept, self.mode = Q(0), Q(0), 'empty'
        else:
            assert mass == hi-lo+1
            self.slope, self.intercept, self.mode = Q(0), weight(a,lo), 'full'

    def line(self, i): return self.intercept+self.slope*i
    def at(self, i):
        assert self.lo <= i <= self.hi
        if self.mode == 'singleton': return self.mass
        if self.mode == 'empty': return Q(0)
        if self.mode == 'full': return Q(1)
        return self.alpha if i == self.p else self.beta if i == self.q else Q(self.p < i < self.q)

    def sums(self, lo, hi):
        lo, hi = max(lo,self.lo), min(hi,self.hi)
        if lo > hi or self.mode == 'empty': return Q(0), Q(0), Q(0)
        if self.mode == 'singleton': return self.mass, self.first, self.value
        if self.mode == 'full': return Q(hi-lo+1), isum(lo,hi), dsum(self.a,lo,hi)
        p, q = max(lo,self.p+1), min(hi,self.q-1)
        m, z, val = (Q(q-p+1), isum(p,q), dsum(self.a,p,q)) if p <= q else (Q(0),Q(0),Q(0))
        for i, y in ((self.p,self.alpha),(self.q,self.beta)):
            if lo <= i <= hi:
                m += y
                z += i*y
                val += weight(self.a,i)*y
        return m,z,val

    def data(self):
        return {'mode':self.mode,'lo':str(self.lo),'hi':str(self.hi),
                'p':None if self.p is None else str(self.p),
                'q':None if self.q is None else str(self.q),
                'slope':str(self.slope),'intercept':str(self.intercept)}

def eps(i,j,k): return -1 if j < i < k else 1

def negative_sum(a, parent, child, b):
    """Sum min(0,eps*(d-childline)) on O(1) contiguous pieces, omitting b."""
    j,k=parent.p,parent.q
    cuts={child.lo,child.hi+1,b,b+1,j,j+1,k,k+1}
    if child.p is not None: cuts.update((child.p,child.p+1,child.q,child.q+1))
    cuts=sorted(v for v in cuts if child.lo <= v <= child.hi+1)
    ans=Q(0); records=[]
    for lo, end in zip(cuts,cuts[1:]):
        hi=end-1
        if lo == b or lo > hi: continue
        sign=eps(lo,j,k)
        c=sign*(weight(a,lo)-child.line(lo))
        cend=sign*(weight(a,hi)-child.line(hi))
        ck((c<=0 and cend<=0) or (c>=0 and cend>=0), 'closed_piece_endpoint_signs')
        term=sign*(dsum(a,lo,hi)-(hi-lo+1)*child.intercept-child.slope*isum(lo,hi))
        if c < 0 or cend < 0:
            ck(term <= 0, 'negative_piece_telescoping_sign')
            ans += term
            records.append({'lo':str(lo),'hi':str(hi),'sign':sign,'sum':str(term)})
        else:
            ck(term >= 0, 'nonnegative_piece_telescoping_sign')
    return ans,records

def side_dual(a, parent, child, side, T, lower, upper):
    b=parent.p if side=='left' else parent.q
    lam=parent.slope-child.slope if side=='left' else child.slope-parent.slope
    nu=child.line(b)-weight(a,b)
    support=min(nu*lower,nu*upper)
    neg,pieces=negative_sum(a,parent,child,b)
    dual=lam*T+support+neg
    pm,pz,pv=parent.sums(child.lo,child.hi)
    dm,dz=child.mass-pm,child.first-pz
    energy=child.value-pv-parent.intercept*dm-parent.slope*dz
    vboundary=child.at(b)-parent.at(b)
    signedmass=dm-vboundary
    ck(lower <= signedmass <= upper, 'child_nonboundary_signed_mass_in_exact_band')
    ck(nu*signedmass==support, 'boundary_value_attains_interval_support')
    ck(T == (-(dz-b*dm) if side=='left' else dz-b*dm), 'actual_signed_side_resource')
    ck(dual==energy>=0, 'two_multiplier_dual_exactly_attains_child_residual_cost')
    return dual,{'side':side,'T':str(T),'mass_lower':str(lower),'mass_upper':str(upper),
       'signed_mass':str(signedmass),'boundary_change':str(vboundary),
       'lambda':str(lam),'nu':str(nu),'support':str(support),'negative_sum':str(neg),
       'dual':str(dual),'primal_energy':str(energy),'negative_pieces':pieces,'child':child.data()}

def finite_controls():
    # Exhaustive small actual fibers, with empty/full/singleton children retained.
    modes=set(); nu_signs=set(); empty_nonboundary=0
    for a in (Q(0),Q(1,3)):
      for r in range(2,7):
       for y in product((Q(0),Q(1,2),Q(1)),repeat=r):
        mass=sum(y,Q(0)); first=sum((i*v for i,v in enumerate(y)),Q(0))
        parent=Profile(a,0,r-1,mass,first)
        if parent.mode!='chord': continue
        j,k=parent.p,parent.q
        for s in range(j+1,k+1):
            ml=sum(y[:s],Q(0)); ql=sum((i*y[i] for i in range(s)),Q(0))
            left=Profile(a,0,s-1,ml,ql)
            right=Profile(a,s,r-1,mass-ml,first-ql)
            pm,pz,_=parent.sums(0,s-1)
            delta0,delta1=ml-pm,ql-pz
            TL,TR=j*delta0-delta1,k*delta0-delta1
            delta=(TR-TL)/(k-j)
            ck(delta==delta0 and TL>=0 and TR>=0, 'correct_difference_resource_coupling')
            dl,lr=side_dual(a,parent,left,'left',TL,delta-(1-parent.alpha),delta+parent.alpha)
            dr,rr=side_dual(a,parent,right,'right',TR,-delta-(1-parent.beta),-delta+parent.beta)
            ck(dl+dr == left.value+right.value-parent.value, 'sum_disjoint_duals_equals_complete_child_gain')
            fl,_=cap.envelope(a,r,j,k,s,'left',TL)
            fr,_=cap.envelope(a,r,j,k,s,'right',TR)
            ck(dl+dr >= fl+fr, 'mass_band_duals_dominate_one_resource_relaxation')
            for ch,T,rec in ((left,TL,lr),(right,TR,rr)):
                modes.add(ch.mode)
                nu=Q(rec['nu']);nu_signs.add((nu>0)-(nu<0))
                b=j if rec['side']=='left' else k
                inds=[i for i in range(ch.lo,ch.hi+1) if i!=b]
                empty_nonboundary += not inds
                actualneg=Q(0)
                for i in inds:
                    e=abs(weight(a,i)-parent.line(i));t=abs(i-b);sg=eps(i,j,k)
                    c=e-Q(rec['lambda'])*t-nu*sg
                    w=sg*(ch.at(i)-parent.at(i))
                    ck(c==sg*(weight(a,i)-ch.line(i)), 'all_index_reduced_coefficient_identity')
                    ck(0<=w<=1 and c*w==min(Q(0),c), 'all_index_child_site_dual_equality')
                    actualneg+=min(Q(0),c)
                ck(actualneg==Q(rec['negative_sum']), 'closed_negative_sum_equals_all_sites')
                # Arbitrary multipliers test the lower bound on the ACTUAL sampled y.
                for lam,nu0 in ((Q(-1),Q(-2)),(Q(0),Q(0)),(Q(1,7),Q(2)),(Q(-3,5),Q(-1,11))):
                    dual=lam*T+min(nu0*Q(rec['mass_lower']),nu0*Q(rec['mass_upper']))
                    energy=Q(0)
                    for i in inds:
                        sg=eps(i,j,k);t=abs(i-b);e=abs(weight(a,i)-parent.line(i))
                        w=sg*(y[i]-parent.at(i));c=e-lam*t-nu0*sg
                        ck(c*w>=min(Q(0),c), 'arbitrary_multiplier_site_lower_bound')
                        dual+=min(Q(0),c);energy+=e*w
                    ck(dual<=energy, 'arbitrary_multiplier_full_side_lower_bound')
    ck(modes=={'empty','full','singleton','chord'}, 'all_child_degenerate_modes_exercised')
    ck(nu_signs=={-1,0,1} and empty_nonboundary>0, 'both_support_directions_zero_and_empty_side_exercised')
    return {'child_modes':sorted(modes),'nu_signs':sorted(nu_signs),'empty_nonboundary_cases':empty_nonboundary}

def huge_controls(finite):
    source=ROOT/'r770/subdivide_7k2.json'
    data=json.loads(source.read_text())
    older=json.loads((ROOT/'r769/subdivide_9k4.json').read_text())
    oldcap=json.loads((ROOT/'r772/capacity_gain.json').read_text())
    pb=next(v for v in older['blocks'] if v['labels']==['R','J'])
    cb=[v for v in data['blocks'] if 'Scut' in v['labels']]
    K=2**496;a,r,s=3*K,K,K//2;C=Q(data['local_budget']['C2'])
    rows=[]
    for row,caprow in zip(data['coarse_extremizer_mismatches'],oldcap['rows']):
        maximum=row['kind']=='maximum'
        def norm(block):
            n=int(block['b'])-int(block['a']);t,z=Q(block['t']),Q(block['z'])
            return (n-t,Q(n*(n-1),2)-z) if maximum else (t,z)
        t,z=norm(pb);parent=Profile(a,0,r-1,t,z)
        tl,zl=norm(cb[0]);tr,zr=norm(cb[1])
        left=Profile(a,0,s-1,tl,zl);right=Profile(a,s,r-1,tr,zr+s*tr)
        j,k=parent.p,parent.q
        ck((j,k)==(int(row['j']),int(row['k'])), 'same_original_parent_chord')
        ck(tl+tr==t and zl+zr+s*tr==z, 'same_original_child_moments_and_parent_global_moments')
        pm,pz,_=parent.sums(0,s-1)
        delta0,delta1=tl-pm,zl-pz
        TL,TR=j*delta0-delta1,k*delta0-delta1
        delta=(TR-TL)/(k-j)
        ck(TL==Q(caprow['left']['target']) and TR==Q(caprow['right']['target']), 'same_original_normalized_side_targets')
        ds=Q(row['actual_left_sum'])-Q(row['coarse_left_sum'])
        dp=Q(row['actual_left_first'])-Q(row['coarse_left_first'])-(a+1)*ds
        if maximum: ds,dp=-ds,-dp
        ck(delta0==ds/(2*C) and delta1==dp/(2*C), 'actual_original_X_normalization_and_complement')
        dl,lr=side_dual(a,parent,left,'left',TL,delta-(1-parent.alpha),delta+parent.alpha)
        dr,rr=side_dual(a,parent,right,'right',TR,-delta-(1-parent.beta),-delta+parent.beta)
        exact=2*C*(dl+dr);gain=Q(row['actual_gain']);old=Q(caprow['capacity_bound'])
        ck(exact==gain==2*C*(left.value+right.value-parent.value), 'original_two_multiplier_certificate_equals_whole_acquired_gain')
        ck(0<old<exact, 'signed_mass_constraint_strictly_recovers_missing_gain')
        rows.append({'kind':row['kind'],'j':str(j),'k':str(k),'alpha':str(parent.alpha),'beta':str(parent.beta),
          'delta':str(delta),'C':str(C),'left':lr,'right':rr,'dual_gain':str(exact),'actual_gain':str(gain),
          'old_capacity_bound':str(old),'additional_certificate':str(exact-old),'dual_to_actual_ratio':'1'})
    ck(len(data['cutoffs'])==18 and len(data['blocks'])==17 and len(data['all_twenty_original_components'])==20,
       'all_original_observations_blocks_and_twenty_occurrences_retained')
    retain={k:data[k] for k in ('cutoffs','all_twenty_original_components',
      'conditional_target_band','conditional_target_gap_upper','literal_N',
      'gap_barrier_retained','both_original_equations_retained','both_actual_roots_same_W_required',
      'both_anchored_errors_retained','universal_prefix_validity_verified','physical_realization_verified',
      'fresh_supplier_to_current_Lean_linkage_verified','Lean_acceptance_claimed','original_pair_excluded','shift61_used')}
    retain.update(source_ref='r770/subdivide_7k2.json',source_sha256=sha(source),
       original_moments_blocks_complete_interval_and_native_consumer_preserved_by_reference=True)
    out={'scope':__doc__,'source_sha256':sha(Path(__file__)),
      'dependency_sha256':{p:sha(ROOT/p) for p in ('r765/two_moment_envelope.py','r769/subdivide_9k4.json',
         'r770/subdivide_7k2.json','r772/capacity_gain.py','r772/capacity_gain.json')},
      'finite_controls':finite,'rows':rows,'retained_native_input':retain,'new_cutoffs':0,'new_log_grid_nodes':0,
      'complete_interval_improvement_claimed':False,'box_dual_equality_verified':True,
      'arithmetic_orbit_attainability_claimed':False,'Lean_acceptance_claimed':False,'verified_milestone_delta':0,
      'checks':dict(CHECKS),'total_checks':sum(CHECKS.values())}
    dest=HERE/'mass_band_dual.json';dest.write_text(json.dumps(out,indent=2)+'\n')
    ctx.prec=256
    def aa(q): q=Q(q);return arb(q.numerator)/q.denominator
    for v in rows:
        print(v['kind'],'DUAL',aa(v['dual_gain']).str(44),'PERCENT',100,
          'ADDITIONAL',aa(v['additional_certificate']).str(40),flush=True)
        for key in ('left','right'):
            z=v[key];print(key,'NU',aa(z['nu']).str(25),'PIECES',len(z['negative_pieces']),flush=True)
    print('CHECKS',out['total_checks'],'SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest),flush=True)

if __name__=='__main__': huge_controls(finite_controls())
