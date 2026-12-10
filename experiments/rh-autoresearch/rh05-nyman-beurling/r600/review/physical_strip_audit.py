"""Blind original physical consumption of the independent wider strip.

No R600 owner source or output is read. All physical realization and
infinite analytic suppliers remain written conditional inputs, not Lean.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
COUNT = Counter()
def ck(ok, key):
    assert ok, key
    COUNT[key] += 1
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(name, path):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def b(q):
    q=Q(q)
    return arb(q.numerator)/q.denominator
def ob(v): return [v.lower().str(110,more=True),v.upper().str(110,more=True)]
def pair(q): return [str(q.numerator),str(q.denominator)]
def iv(v): return arb(v[0]).union(arb(v[1]))

def main():
    ctx.prec=1536
    strip=read(HERE/'strip_audit.json')
    old=read(ROOT/'r597/refined_source.json')
    inp=read(ROOT/'r519/input.json')
    ck(strip['program_sha256']==sha(HERE/'strip_audit.py'),'independent_strip_program_identity')
    ck(strip['retained_r597_sha256']==sha(ROOT/'r597/refined_source.json'),'independent_strip_baseline_identity')
    ck(old['input_sha256']==sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_original_source_identity')
    ck((inp['b'],inp['d'],inp['sigma'])==(1000,2001,1),'literal_original_height')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(432,448,26800,580,'1/90'),'unchanged_current_grid_and_frequency')
    aq=Q(int(inp['a_num']),int(inp['a_den']))
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,'same_literal_moving_coefficient')
    h=arb(1)/90; d=2*arb.pi()/5
    debit=2/(3*d.cos()**3*((2*arb.pi()*d/h).exp()-1))
    ck(debit<arb('1e-306'),'independent_current_strip_threshold')
    errors={k:arb(v) for k,v in old['error_components'].items()}
    ck(len(errors)==9,'all_nine_original_debits_observed')
    olddisc=errors['discretization']
    errors['discretization']=debit
    for k,v in old['error_components'].items():
        if k!='discretization':ck(errors[k].contains(arb(v)),'each_nontarget_debit_preserved')
    analytic=sum((v.upper() for v in errors.values()),arb(0))
    finite=arb(old['finite_grid'])
    raw=finite+arb(0,analytic.upper())
    serialized_finite=old['finite_grid']
    serialized_complete=raw.str(500,more=True)
    ck(arb(serialized_complete).contains(raw),'complete_outward_serialization')
    ctx.prec=22000
    rebuilt=arb(serialized_finite)+arb(0,analytic.upper())
    source=rebuilt.union(arb(serialized_complete))
    ck(arb(old['complete_source']).contains(source),'new_source_nested_in_old_complete_source')
    physmod=load('r600_independent_physical_base',ROOT/'r590/review/independent_checks.py')
    phys=physmod.physical(inp,source)
    lo,hi=(Q(int(x[0]),int(x[1])) for x in phys['root_band'])
    oldphys=read(ROOT/'r597/native_child.json')
    oldlo,oldhi=(Q(int(x[0]),int(x[1])) for x in oldphys['original_root_band'])
    ck(oldlo<lo<hi<oldhi,'strict_root_band_nesting_in_r597')
    ds,nxt=physmod.common_cf(lo-int(inp['chart_integer']),hi-int(inp['chart_integer']))
    oldds,oldnxt=physmod.common_cf(oldlo-int(inp['chart_integer']),oldhi-int(inp['chart_integer']))
    ck(len(oldds)==2803 and oldnxt==[2,3] and ds[:2803]==oldds,'all_original_2803_common_digits_preserved')
    sm=read(ROOT/'r519/smooth.json')
    originalY=read(ROOT/'r558/joint_supplier.json')['physical']
    Y=arb(originalY['fresh_Y_ball_absolute_precision_retained'])
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
    anchor=smooth-source+arb(0,green)
    def domain(x): return abs(arb(sm['original_window_coordinate'])+Y*b(x-yc))<1
    def value(x):
        ck(domain(x),'fan_point_in_original_physical_domain')
        hh=b(abs(x-yc))
        return anchor+Y*b(x-yc)+arb(0,(hh*(14-hh.log()+arb(3)/2)).upper())
    parent=next(x for x in phys['centers'] if x['stage']==2803)
    parent_old=next(x for x in oldphys['centers'] if x['stage']==2803)
    r=Q(int(parent['center'][0]),int(parent['center'][1]));q=int(parent['q']);qp=int(parent['qprev'])
    alpha=Q(qp,q)
    ck(pair(r)==parent_old['r'] and str(q)==parent_old['q'] and str(qp)==parent_old['qprev'],'identical_odd_parent_rational_and_full_denominators')
    ck(r.denominator==q and q.bit_length()==4793 and parent['epsilon']==-1,'literal_parent_bits_and_orientation')
    cut=r-Q(1,q*(3*q+qp));qn=3*q+qp
    ck(cut.denominator==qn and qn.bit_length()==4795,'literal_third_child_full_physical_denominator')
    Fcut=value(cut)
    branch='both_below_cut' if hi<cut else 'both_above_cut' if lo>cut else 'containing_band_straddles_cut'
    wlo=q*q*(r-hi);whi=q*q*(r-lo);r3=Q(1,3+alpha)
    phase_lo,phase_hi=1/whi-alpha,1/wlo-alpha
    ck(0<wlo<whi<Q(1,2),'same_original_odd_parent_half_cylinder')
    ck(domain(r) and domain(r-Q(1,2*q*q)),'whole_original_half_cylinder_domain')
    ck(Fcut<0,'third_child_definitely_negative')
    ck(lo>cut and whi<r3 and phase_lo>3,'both_original_roots_strictly_above_physical_cut')
    C=(2*arb.pi()).log()-arb.const_euler()-1
    samples={}
    for n in range(1,41):
        cn=r-Q(1,q*(n*q+qp));qc=n*q+qp
        ck(cn.denominator==qc,'fan_child_full_reduced_denominator')
        FF=value(cn);DD=arb(qc)**3*FF
        pp=qc*(Y+arb(0,(14+arb(qc).log()+2).upper()))-C
        sign=1 if FF>0 else -1 if FF<0 else 0
        cap=max(arb(0),-DD.lower())
        slab=bool(cap==0 or pp.lower()>1+(4*cap).log())
        ck(slab,'same_joint_box_middle_slab_exclusion')
        samples[str(n)]={'center':pair(cn),'q':str(qc),'q_bits':qc.bit_length(),'F':ob(FF),'D':ob(DD),'p_positive':ob(pp),'sign':sign,'slab_excluded':slab}
    firstpos=min(int(n) for n,row in samples.items() if row['sign']==1)
    c0=Q(int(samples[str(firstpos)]['center'][0]),int(samples[str(firstpos)]['center'][1]))
    maxh=b(max(abs(c0-yc),abs(r-yc)))
    lower=(anchor+Y*b(c0-yc)-maxh*(14-maxh.log()+arb(3)/2)).lower()
    ck(Y>0 and domain(c0) and domain(r) and 0<maxh<1 and lower>0,'uniform_all_later_fan_height_positive')
    ck(iv(parent['D'])>0,'terminal_one_positive_height')
    newgap=iv(phys['complete_source_gap_consumer']['new_gap'])
    oldgap=iv(oldphys['complete_source_gap_barrier'])
    ck(newgap.lower()>oldgap.upper(),'same_original_pair_complete_gap_barrier_strictly_increased')
    out={'scope':'blind independent conditional same-original-source physical consumption; no Lean or original-root existence/exclusion',
         'program_sha256':sha(Path(__file__)),
         'independent_strip_result_sha256':sha(HERE/'strip_audit.json'),
         'r597_source_sha256':sha(ROOT/'r597/refined_source.json'),
         'r597_native_sha256':sha(ROOT/'r597/native_child.json'),
         'input_sha256':sha(ROOT/'r519/input.json'),
         'unchanged_finite_grid':serialized_finite,
         'new_grid_node_count':0,
         'complete_source':serialized_complete,
         'source_radius':ob(source.rad()),'analytic_radius':ob(analytic),
         'discretization':ob(debit),'old_discretization':ob(olddisc),
         'error_components':{k:v.str(150,more=True) for k,v in errors.items()},
         'all_nontarget_debit_strings':{k:v for k,v in old['error_components'].items() if k!='discretization'},
         'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
         'physical':phys,
         'root_band_strictly_nested_in_r597':True,
         'contraction_from_r597':ob(b((oldhi-oldlo)/(hi-lo))),
         'common_cf_length':len(ds),'new_digits_after2803':ds[2803:],'next_digit_range':nxt,
         'parent_q_bits':q.bit_length(),'child_q_bits':qn.bit_length(),
         'third_child':{'center':pair(cut),'F':ob(Fcut),'sign':-1,'branch':branch,
                        'w_root':ob(b(wlo).union(b(whi))),
                        'r3':ob(b(r3)),
                        'reciprocal_phase':ob(b(phase_lo).union(b(phase_hi))),
                        'strict_crossing_excluded_by_containing_tube':True,
                        'both_ties_excluded_by_containing_tube':True},
         'fan_samples':samples,'first_positive_sample':firstpos,
         'uniform_all_later_fan_height_lower':ob(lower),
         'same_original_pair_gap_lower':newgap.lower().str(110,more=True),
         'both_original_equations_fixed_T0_literal_N_preserved':True,
         'original_pair_exclusion_claimed':False,
         'owner_r600_result_read':False,
         'counts':dict(COUNT),'inherited_counts':dict(physmod.COUNT),
         'total_assertions':sum(COUNT.values())+sum(physmod.COUNT.values())}
    (HERE/'physical_strip_audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('common_cf_length','new_digits_after2803','next_digit_range','source_radius','contraction_from_r597','same_original_pair_gap_lower','total_assertions')},indent=2))
    print(json.dumps(out['third_child'],indent=2))

if __name__=='__main__':main()
