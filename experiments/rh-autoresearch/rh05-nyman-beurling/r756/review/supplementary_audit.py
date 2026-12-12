"""Supplementary bounded audit after sealing the independent split certificate.

Uses the sealed independent direct physical endpoints to test the additional
primary lower anchor. Radius gains for future subdivision acquire no moments.
This is an uncompiled conditional diagnostic, not universal supplier acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info[:2]==(3,12)
sys.set_int_max_str_digits(200000);ctx.prec=20000
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(v):
    v=Q(v);return arb(v.numerator)/v.denominator
s=spec_from_file_location('independent_split_audit',HERE/'first_split_review.py')
h=module_from_spec(s);s.loader.exec_module(h)
sealed={'first_split_review.py':'4fd83e4a4735589b0387f1e463f48a0352eacb56a32b98b0ba251d273682c238',
        'first_split_review.json':'d73bd498c66901f036bf56aa9d91d7830ba8b8a156258cc91d5a5b7b899fed93'}
for p,digest in sealed.items():ck(sha(HERE/p)==digest,'original_independent_seals_preserved')
b=json.loads((HERE/'first_split_review.json').read_text())
a=json.loads((HERE.parent/'split_block_moment.json').read_text())
p=b['physical_consumer'];chart=p['full_original_chart']
D,E,P,R0=map(int,[chart['D60'],chart['E'],chart['P'],chart['R0']])
x=lambda v:(P*v+R0)/(D*v+E)
x0=x(Q(1));inp=json.loads((ROOT/'r519/input.json').read_text());yc=Q(int(inp['y_num']),int(inp['y_den']))
sm=json.loads((ROOT/'r519/smooth.json').read_text());phy=json.loads((ROOT/'r558/joint_supplier.json').read_text())
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);sc=arb(sm['original_window_coordinate'])
F=p['intersected_reference_F'];flo,fhi=aa(F['lower_exact']),aa(F['upper_exact']);mlo,mhi=Y-1-5/Y,Y+1+5/Y
eps=aa(Q(1,10**300));rows=[]
for v in [Q(5089,10000),Q(10179,20000),Q(509,1000),Q(2551,5000)]:
    point=x(v);disp=point-x0;d=aa(disp);wc=sc+Y*aa(point-yc)
    ck(disp==(1-v)/((D*v+E)*(D+E))>0,'supplementary_full_chart_displacement')
    ck(0<d<arb(1)/2 and -1<wc<1,'supplementary_anchor_original_same_W')
    ck(point.denominator==D*v.numerator+E*v.denominator,'supplementary_literal_full_denominator')
    modulus=d*(arb(3)/2-d.log());lo=flo+mlo*d-modulus-eps;hi=fhi+mhi*d+modulus+eps
    sign=1 if lo>0 else -1 if hi<0 else 0
    arg=(1000*point+1)/(2001*point+2)
    primary=next(r for r in a['anchor_rows'] if Q(r['v'])==v)
    ck(arb(primary['uniform_right_lower'])<lo and hi<arb(primary['uniform_left_upper']),'supplementary_direct_anchor_inside_primary_ball')
    ck(primary['physical_denominator']==str(point.denominator) and primary['Hphys_denominator']==str(arg.denominator),'supplementary_full_primary_denominator_agreement')
    rows.append({'v':str(v),'sign':sign,'lower':h.h.outward(lo.lower()),'upper':h.h.outward(hi.upper()),
                 'physical_denominator':str(point.denominator),'Hphys_denominator':str(arg.denominator),'window_coordinate':h.h.outward(wc)})
by={Q(r['v']):r for r in rows}
ck(by[Q(10179,20000)]['sign']==1 and by[Q(2551,5000)]['sign']==-1,'stronger_primary_band_independently_certified_supplementarily')
ck(Q(2551,5000)-Q(10179,20000)==Q(1,800),'stronger_band_exact_gap')
K=2**496;T=3*K//2;L=2*K
Dkernel=h.h.abs_kernel;C2=Q(b['local_budget']['C2'])
first=C2*(Dkernel(K,T)[2]-Dkernel(K,5*K//4)[2]-Dkernel(5*K//4,T)[2])
second=C2*(Dkernel(T,L)[2]-Dkernel(T,7*K//4)[2]-Dkernel(7*K//4,L)[2])
ck([first,second]==list(map(Q,a['next_split_radius_savings_exact'])),'exact_next_radius_gains_without_moment_acquisition')
def leading(a,b):return 1/a**2+1/b**2-8/(a+b)**2
coef1=leading(Q(1),Q(3,2))-leading(Q(1),Q(5,4))-leading(Q(5,4),Q(3,2))
coef2=leading(Q(3,2),Q(2))-leading(Q(3,2),Q(7,4))-leading(Q(7,4),Q(2))
ck((coef1,coef2)==(Q(19136,245025),Q(37568,1863225)),'exact_leading_next_radius_coefficients')
ck(first>second>0 and not a['next_split_data_acquired'],'future_exact_moments_unacquired')
ck(a['all_twenty_original_components']==p['all_twenty_original_components'],'all_twenty_original_occurrences_retained')
ck(a['literal_N']==p['literal_N'] and a['gap_barrier_retained']==p['gap_barrier_retained'],'literal_N_and_gap_barrier_retained')
ck(a['source_read_snapshot']==p['requested_fixed_input_commit'] and a['observed_current_source_snapshot']!=a['source_read_snapshot'],'current_and_inherited_source_read_snapshots_distinct')
ck(not a['fresh_supplier_to_current_Lean_linkage_verified'],'supplier_to_current_Lean_link_unverified')
ck(all(not a[k] for k in ['universal_prefix_validity_verified','physical_source_realization_verified','Lean_acceptance_claimed','original_pair_excluded','shift61_used']),'claim_boundaries_retained')
out={'scope':__doc__,'program_sha256':sha(Path(__file__)),'sealed_independent_hashes':sealed,
     'primary_program_sha256':sha(HERE.parent/'split_block_moment.py'),'primary_result_sha256':sha(HERE.parent/'split_block_moment.json'),
     'supplementary_anchors':rows,'stronger_conditional_band':['10179/20000','2551/5000'],'conditional_gap_upper':'1/800',
     'next_radius_savings_exact':list(map(str,[first,second])),'next_radius_savings':[h.h.outward(aa(first)),h.h.outward(aa(second))],
     'next_leading_coefficients':list(map(str,[coef1,coef2])),'next_moments_acquired':False,
     'universal_supplier_verification_claimed':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,
     'checks':dict(C),'total_checks':sum(C.values())}
target=HERE/'supplementary_audit.json';target.write_text(json.dumps(out,indent=2)+'\n')
print('AUDIT_CHECKS',out['total_checks'])
for row in rows:print('ANCHOR',row['v'],row['sign'],arb(row['lower']).str(35),arb(row['upper']).str(35))
print('NEXT_RADIUS_GAINS',*[aa(x).str(35) for x in [first,second]])
print('LEADING_COEFFICIENTS',coef1,coef2)
print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(target))
