"""A wider analytic strip for the unchanged Bernoulli log-Laplace grid.

Requires Python >=3.12 and python-flint >=0.8.0. Directed finite arithmetic
checks support a written analytic argument; no Lean acceptance is asserted.
Run this file directly; inputs are located relative to its source tree.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(ok, name): assert ok, name; COUNT[name] += 1
def ab(x): x = Q(x); return arb(x.numerator)/x.denominator
def st(x, n=500): return x.str(n, more=True)
def pair(x): return [str(x.numerator), str(x.denominator)]
def outer(x): return [st(x.lower(),100), st(x.upper(),100)]
def load(name,p):
    s=importlib.util.spec_from_file_location(name,p)
    m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m

def source():
    ctx.prec = 2048
    old = read(ROOT/'r597/refined_source.json')
    inp = read(ROOT/'r519/input.json')
    ck(old['program_sha256']==sha(ROOT/'r597/refine_source.py'), 'retained_source_producer')
    ck(old['input_sha256']==sha(ROOT/'r519/input.json')==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7', 'literal_source_identity')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==
       (432,448,26800,580,'1/90'), 'same_grid_and_cutoffs')
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    aq = Q(int(inp['a_num']),int(inp['a_den']))
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))), 'literal_2001_coefficient')
    ck(abs(aq)<=1, 'uniform_coefficient_domain')
    h=arb(1)/90; d=3*arb.pi()/8
    # |B2|<=1/6, |B3|<=1/8, zeta(3)<=zeta(2)<=2.
    # A=sum |n B2-a B3/3|/n^3 <=5/12.
    boundary_constant=(arb(5)/6)/d.cos()**3
    ck(0<d<arb.pi()/2 and d.cos()>arb(1)/3, 'admissible_wider_strip')
    ck(boundary_constant<24, 'explicit_boundary_constant')
    disc=24/((2*arb.pi()*d/h).exp()-1)
    old_formula=5/((2*arb.pi()**2/(3*h)).exp()-1)
    er=dict(old['error_components'])
    ck(len(er)==9 and arb(er['discretization']).contains(old_formula), 'old_nine_debits_and_strip_formula')
    er['discretization']=st(disc,150)
    for k,v in old['error_components'].items():
        if k!='discretization': ck(er[k]==v, 'every_other_analytic_debit_unchanged')
    finite=arb(old['finite_grid'])
    radius=sum((arb(v).upper() for v in er.values()),arb(0))
    complete=finite+arb(0,radius.upper())
    ck(disc<arb('2e-287'), 'new_discretization_bound')
    ck(arb(old['complete_source']).contains(complete), 'new_complete_ball_inside_old')
    out={
        'scope':'unchanged finite source; conditional wider-strip estimate; not Lean',
        'program_sha256':sha(Path(__file__)), 'input_sha256':old['input_sha256'],
        'old_source_sha256':sha(ROOT/'r597/refined_source.json'),
        'K_bits':432,'B_bits':448,'left':26800,'right':580,'h':'1/90',
        'new_grid_nodes':0,'finite_grid':old['finite_grid'],
        'strip_half_width':'3*pi/8','boundary_constant':outer(boundary_constant),
        'discretization_bound':st(disc,150),'error_components':er,
        'analytic_radius':st(radius,150),'complete_source':st(complete),
        'old_discretization_bound':old['error_components']['discretization'],
        'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
        'both_original_equations_and_literal_N_preserved':True,
        'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,
        'verified_metric_delta':0}
    ck(out['finite_grid']==old['finite_grid'], 'unchanged_serialized_finite_ball')
    ck(arb(out['complete_source']).contains(complete), 'outward_complete_serialization')
    out['assertions']=dict(COUNT);out['total_assertions']=sum(COUNT.values())
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
    return out

def physical(fresh):
    ctx.prec=22000; COUNT.clear()
    utils=load('r600_geometry',ROOT/'r597/native_child.py')
    inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
    geo=read(ROOT/'r519/anchor_exclusion.json')
    old=read(ROOT/'r597/native_child.json')
    oldsource=read(ROOT/'r597/refined_source.json')
    phys=read(ROOT/'r558/joint_supplier.json')['physical']
    ck(sha(ROOT/'r519/input.json')==sm['input_sha256']==fresh['input_sha256']==old['input_sha256'], 'one_original_input')
    ck(old['program_sha256']==sha(ROOT/'r597/native_child.py'), 'retained_physical_producer')
    ck(fresh['program_sha256']==sha(Path(__file__)), 'fresh_source_producer')
    ck(fresh['finite_grid']==oldsource['finite_grid'], 'identical_finite_source')
    for k,v in oldsource['error_components'].items():
        if k!='discretization': ck(fresh['error_components'][k]==v, 'unchanged_inherited_debit')
    radius=sum((arb(v).upper() for v in fresh['error_components'].values()),arb(0))
    src=(arb(fresh['finite_grid'])+arb(0,radius.upper())).union(arb(fresh['complete_source']))
    ck(arb(oldsource['complete_source']).contains(src), 'serialized_union_inside_old_complete_ball')
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    Fa=smooth-src+arb(0,green)
    Y=arb(phys['fresh_Y_ball_absolute_precision_retained'])
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    def value(x):
        h=ab(abs(x-yc))
        er=arb(0) if h==0 else h*(14-h.log()+arb(3)/2)
        return Fa+Y*ab(x-yc)+arb(0,er.upper())
    def domain(x): return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
    qc,rc,pn,pv,integer=(int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
    p0,pp0,q0,qp0=map(int,geo['surviving_root_candidate_odd_chart']['matrix'])
    z=(1+Q(253213163,1337468359))/(2+Q(253213163,1337468359))
    chart=(p0+pp0*z)/(q0+qp0*z);star=integer+(pn+pv*chart)/(qc+rc*chart)
    rstar=Q(1,2*star.denominator**2);spread=14-ab(6*rstar).log()+arb(3)/2
    ck(domain(star) and Y.lower()>spread, 'physical_localization_domain')
    Fs=value(star)
    loR=(-Fs.upper()/(Y.upper()+spread)/ab(rstar)).lower()
    hiR=(-Fs.lower()/(Y.lower()-spread)/ab(rstar)).upper()
    ck(6<loR<hiR<14, 'original_localization_box')
    low=star+Q(str(loR.fmpq()))*rstar; high=star+Q(str(hiR.fmpq()))*rstar
    oldlow,oldhigh=(Q(int(a),int(b)) for a,b in old['original_root_band'])
    ck(oldlow<low<high<oldhigh, 'strictly_nested_original_root_band')
    ck(domain(low) and domain(high), 'whole_band_in_physical_domain')
    ds,unresolved=utils.common_cf(low-integer,high-integer)
    oldds,_=utils.common_cf(oldlow-integer,oldhigh-integer)
    ck(ds[:len(oldds)]==oldds and len(oldds)==2803, 'all_common_digits_preserved')
    parent=next(v for v in old['centers'] if v['stage']==2803)
    r=Q(*map(int,parent['r']));q=int(parent['q']);qp=int(parent['qprev'])
    c3=r-Q(1,q*(3*q+qp));q3=3*q+qp;F3=value(c3)
    ck(c3.denominator==q3 and q.bit_length()==4793 and q3.bit_length()==4795, 'full_physical_denominators')
    ck(domain(c3) and F3.upper()<0, 'third_child_strictly_negative')
    ck(c3<low<high<r, 'both_roots_on_one_strict_side_of_child')
    # Independent physical comparison excludes crossing and either endpoint tie.
    u0,u1=sorted((-q*q*(low-r),-q*q*(high-r)))
    v0,v1=1/u1-Q(qp,q),1/u0-Q(qp,q)
    ck(3<v0<v1<4, 'common_next_digit_three')
    pp,p,qqp,qq=1,0,0,1
    for digit in ds: pp,p,qqp,qq=p,digit*p+pp,qq,digit*qq+qqp
    C=(2*arb.pi()).log()-arb.const_euler()-1; M=arb.pi()**2/36
    Pj=(2*arb(qq)).log()+4*(C+1)+4+44*M
    gap=arb(qq)*(Y-14-Pj)-arb(3)/2-3*M
    oldgap=arb(old['complete_source_gap_barrier'][0]).union(arb(old['complete_source_gap_barrier'][1]))
    ck(gap.lower()>oldgap.upper(), 'stronger_same_original_pair_gap_barrier')
    out={
        'scope':'conditional same-original-source physical consumer; not Lean',
        'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
        'input_sha256':fresh['input_sha256'],'old_band_sha256':sha(ROOT/'r597/native_child.json'),
        'complete_source_radius':outer(src.rad()), 'F_third_child':outer(F3),
        'third_child':pair(c3),'full_parent_denominator_bits':q.bit_length(),
        'full_child_denominator_bits':q3.bit_length(),
        'original_root_band':[pair(low),pair(high)],'band_width':outer(ab(high-low)),
        'contraction':outer(ab((oldhigh-oldlow)/(high-low))),
        'new_common_cf_length':len(ds),'new_common_digits_after_2803':ds[2803:],
        'unresolved_next_digit_range':unresolved,'parent_reciprocal_root_phase':outer(ab(v0).union(ab(v1))),
        'fixed_child_actual_crossing_and_both_ties_excluded':True,
        'gap_barrier_full_denominator':str(qq),'gap_barrier_common_stage':len(ds),
        'complete_source_gap_barrier':outer(gap),
        'both_original_equations_and_literal_N_preserved':True,
        'original_pair_exclusion_claimed':False,'root_existence_claimed':False,
        'Lean_verification_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'native_child.json').write_text(json.dumps(out,indent=2)+'\n')
    return out

if __name__=='__main__':
    s=source(); print(json.dumps({k:v for k,v in s.items() if k not in ('finite_grid','complete_source','error_components')},indent=2),flush=True)
    p=physical(s); print(json.dumps({k:v for k,v in p.items() if k not in ('original_root_band','third_child','gap_barrier_full_denominator')},indent=2),flush=True)
