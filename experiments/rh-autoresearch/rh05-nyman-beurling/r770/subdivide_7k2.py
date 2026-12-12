"""Original degree-four moments split only (3K,4K] at 7K/2.

Universal prefix budgets, analytic physical suppliers and both actual roots'
same-window membership remain hypotheses. Requires Python3.12 and python-flint.
No Lean acceptance, original-pair exclusion or arithmetic extremizer is claimed.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import gcd
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(200000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()

def ck(v, name):
    assert v, name
    COUNTS[name] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT / p).read_text())
def load(name, path):
    spec = spec_from_file_location(name, ROOT / path)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj

prior = load('sharp758', 'r758/fixed_sum_envelope.py')
moment = load('original753', 'r753/block_moment.py')
envelope, median, aa = prior.envelope, prior.median, prior.aa
outward = moment.outward
degree4 = load('degree4_766','r766/degree_four_moments.py')
twom = load('two_moment765','r765/two_moment_envelope.py')
moments = degree4.moments
sys.set_int_max_str_digits(200000)

def main():
    degree4.controls(ck);ctx.prec=60000
    inp,old,base_m=rd('r519/input.json'),rd('r769/subdivide_9k4.json'),rd('r766/two_moment_acquisition.json')
    ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7', 'original_input_hash')
    for obj in [old,base_m]:
      for p,h in obj['dependency_sha256'].items(): ck(sha(ROOT/p)==h, 'unchanged_inherited_inputs')
    A,S=int(inp['A']),int(inp['S']);K=2**496;Pcut=32*K;B=2**512
    labels=['K','Icut','Wcut','U','Qcut','T','Vcut','L','Ncut','Hcut','R','Scut','J','Ocut','M','P12','P','P32']
    cuts=[K,271*K//256,9*K//8,5*K//4,11*K//8,3*K//2,7*K//4,2*K,9*K//4,5*K//2,3*K,7*K//2,4*K,1363*K//256,8*K,12*K,16*K,Pcut]
    ck(gcd(A,S)==1 and Q(int(inp['y_num']),int(inp['y_den']))%1==Q(A,S) and 0<K and all(a<b for a,b in zip(cuts,cuts[1:])) and Pcut<B<S,'original_phase_cutoff_order')
    vals={};depths={}
    for label,N in zip(labels,cuts):
      XX,ZZ,VV,WW,depth,*_=moments(A,S,N)
      depths[label]=depth
      for name,v in zip(('X','Z','V','W'),(XX,ZZ,VV,WW)):
        vals[name+'_'+label]=v
        if label!='Scut':ck(v==Q(old['moments_exact'][name+'_'+label]),'sixty_eight_original_observations_reacquired_exactly')
      for offset in (-2,-1,1,2):
        xx,zz,vv,ww,*_=moments(A,S,N+offset)
        sign=1 if offset>0 else -1
        lo,hi=sorted((N,N+offset));dx=dz=dv=dw=Q(0)
        for n in range(lo+1,hi+1):
          t=Q(n*A%S,S);u=t*t-t+Q(1,6)-Q(1,6*S*S)
          dx+=u;dz+=t**3-Q(3,2)*t*t+t/2;dv+=n*u;dw+=n*n*u
        ck((xx-XX,zz-ZZ,vv-VV,ww-WW)==(sign*dx,sign*dz,sign*dv,sign*dw),'huge_original_all_four_moments_bidirectional_controls')
    mu=Q(1,6*S*S)
    C,C3=map(Q,[base_m['local_budget']['C2'],base_m['local_budget']['C3']])
    g2,g3=map(Q,[base_m['global_budget']['C2'],base_m['global_budget']['C3']])
    ck(all(abs(vals['X_'+lab])<=C and abs(vals['Z_'+lab])<=C3 for lab in labels),'all_original_endpoints_in_budget_only')
    coeff=Q(int(inp['a_num']),int(inp['a_den']));yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(coeff==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(coeff)<1,'original_physical_coefficient')
    fixed=-vals['X_K']/(K+1)**2+coeff*vals['Z_K']/(3*(K+1)**3)
    rem=mu/K+C*(Q(1,(Pcut+1)**2)-Q(1,(B+1)**2))+g2/(B+1)**2
    rem+=abs(coeff)/3*(C3*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+g3/(B+1)**3)
    oldrem=Q(old['remaining_radius_exact']);Dblock=Q(1,(16*K+1)**2)-Q(1,(32*K+1)**2)
    ck(oldrem==rem, 'complete_32K_continuation_unchanged')
    low=high=fixed;rows=[]
    for al,bl,a,b in zip(labels,labels[1:],cuts,cuts[1:]):
      total=(b+1)*vals['X_'+bl]-(a+1)*vals['X_'+al]-(vals['V_'+bl]-vals['V_'+al])
      vals['S_'+al+bl]=total
      first=(b*(b+1)*vals['X_'+bl]-a*(a+1)*vals['X_'+al]-(vals['W_'+bl]-vals['W_'+al])+(vals['V_'+bl]-vals['V_'+al]))/2
      vals['T_'+al+bl]=first
      ll,hh=twom.envelope(a,b,C,total,first)
      pl,ph=envelope(a,b,C,total)
      t=(b-a+total/C)/2
      z=(Q((b-a)*(b-a-1),2)+(first-(a+1)*total)/C)/2
      zlo,zhi=twom.moment_range(b-a,t)
      ck(0<t<b-a and zlo<z<zhi,'actual_two_moment_feasibility_strict_interior')
      ck(pl<ll<hh<ph,'each_actual_two_moment_interval_strictly_improves_both_endpoints')
      if 'Scut' not in (al,bl):
        previous=next(row for row in old['blocks'] if row['a']==str(a) and row['b']==str(b))
        ck(total==Q(previous['sum_exact']) and first==Q(previous['first_moment_exact']) and ll==Q(previous['lower']) and hh==Q(previous['upper']),'fifteen_other_two_moment_blocks_literal')
      else:
        ck(-C*(Q(1,(a+1)**2)-Q(1,(b+1)**2))<ll<hh<C*(Q(1,(a+1)**2)-Q(1,(b+1)**2)),'each_child_strictly_improves_uniform_box')
      vl,prof,nmin=twom.minimize(a,b-a,t,z)
      vc,comp,nmax=twom.minimize(a,b-a,b-a-t,Q((b-a)*(b-a-1),2)-z)
      ck(1<=nmin<=4 and 1<=nmax<=4,'original_huge_block_constant_candidates')
      low+=ll;high+=hh
      def profile_data(pp):
        return None if pp is None else dict(zip(('j','m','gamma','beta'),map(str,pp)))
      rows.append({'labels':[al,bl],'a':str(a),'b':str(b),'sum_exact':str(total),'first_moment_exact':str(first),
                   't':str(t),'z':str(z),'zmin':str(zlo),'zmax':str(zhi),'lower':str(ll),'upper':str(hh),
                   'sum_only_lower':str(pl),'sum_only_upper':str(ph),'lower_gain_exact':str(ll-pl),'upper_gain_exact':str(ph-hh),
                   'radius':str((hh-ll)/2),'center':str((hh+ll)/2),'minimum_profile':profile_data(prof),'complement_profile':profile_data(comp),
                   'minimum_candidates':nmin,'complement_candidates':nmax})
    low-=rem;high+=rem
    pc,pr=Q(old['intersection_center_exact']),Q(old['intersection_radius_exact'])
    ck(pc-pr<low<high<pc+pr,'complete_split_interval_strictly_nests')
    il,ih=max(pc-pr,low),min(pc+pr,high);center,radius=(il+ih)/2,(ih-il)/2
    ck(il<0<ih,'actual_tail_sign_unresolved')
    # Exactly one signed source head and one composite radius change.
    base=rd('r751/right128.json');heads=old['all_retained_centers'].copy();radii=old['all_retained_radii'].copy()
    hs,rs=old['replaced_slots']['head'],old['replaced_slots']['composite_radius']
    ck(len(heads)==len(radii)==len(old['all_twenty_original_components'])==20,'all_twenty_occurrences')
    fixedrad=sum((arb(v).upper() for v in [base['retained_two_suppliers']['increment_strip_discretization'],base['LEFT1088_remainder_retained'],base['selected_complete_remainder'],base['serialization_surcharge_retained']]),arb(0))
    heads[hs]=outward(arb(base['signed_head'])+aa(center));radii[rs]=outward((fixedrad+aa(radius)).upper())
    ck(all(heads[i]==old['all_retained_centers'][i] for i in range(20) if i!=hs),'nineteen_other_heads_literal')
    ck(all(radii[i]==old['all_retained_radii'][i] for i in range(20) if i!=rs),'nineteen_other_radii_literal')
    source=sum(map(arb,heads),arb(0))+arb(0,sum((arb(v).upper() for v in radii),arb(0)).upper())
    sm,phy,cc=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);uq=Q(*map(int,cc['r']))*q;ck(uq.denominator==1,'integer_chart_numerator')
    U0=int(uq);U1,remainder=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(remainder==0 and U1*q-U0*q0==1 and P*E-R0*D==-1 and min(D,E)>0,'original_decreasing_chart_full_denominators')
    def x(v):return (P*v+R0)/(D*v+E)
    x0=x(Q(1));dd=aa(x0-yc)
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);wc=arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<wc+Y*dd<1 and 2/Y<arb(1)/2,'reference_same_original_window')
    ck(sm['smooth_floor_places']==4037,'full4037_place_smooth_floor')
    scale=10**4037
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(dd)*(arb(31)/2-abs(dd).log())
    level=smooth-source+Y*dd+arb(0,green)+arb(0,transport.upper())
    before=list(map(arb,old['complete_parent_level_bounds']))
    ck(before[0]<level.lower()<level.upper()<before[1],'complete_physical_enclosure_strictly_nests')
    ck(abs(level.lower()-before[0]-aa(pc-center+pr-radius))<arb('4e-305') and abs(level.upper()-before[1]-aa(pc-center-pr+radius))<arb('4e-305'),'signed_source_physical_subtraction')
    mlo,mhi,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-mlo<eps.log(),'uniform_exterior_debit')
    anchors=[]
    for v in map(Q,['509461/1000000','509695/1000000','50946/100000','509696/1000000','509459/1000000','509697/1000000','50945/100000','5097/10000','50933/100000','101967/200000','50931/100000','10197/20000','50989/100000','101853/200000','101979/200000','4079/8000','5093/10000','25493/50000']):
      pt=x(v);delta=pt-x0;ds=aa(delta);omega=ds*(arb(3)/2-ds.log())
      ck(delta==(1-v)/((D*v+E)*(D+E))>0,'full_denominator_displacement')
      ck(-1<wc+Y*aa(pt-yc)<1 and 0<ds<arb(1)/2,'anchor_same_original_window')
      ll=level.lower()+mlo*ds-omega-eps;hh=level.upper()+mhi*ds+omega+eps
      arg=(1000*pt+1)/(2001*pt+2)
      anchors.append({'v':str(v),'lower':outward(ll.lower()),'upper':outward(hh.upper()),'physical_denominator':str(pt.denominator),'Hphys_denominator':str(arg.denominator)})
    target_ok=bool(arb(anchors[0]['lower'])>0 and arb(anchors[1]['upper'])<0)
    ck(arb(anchors[2]['lower'])>0 and arb(anchors[3]['upper'])<0,'previous_original_band_retained')
    lowergain=il-(pc-pr);uppergain=(pc+pr)-ih
    ck(lowergain>0 and uppergain>0,'both_complete_endpoints_strictly_improve')
    parent=next(row for row in old['blocks'] if row['labels']==['R','J'])
    children=[row for row in rows if 'Scut' in row['labels']]
    ck(len(children)==2,'only_two_child_blocks')
    ck(sum(map(lambda r:Q(r['sum_exact']),children),Q(0))==Q(parent['sum_exact']) and sum(map(lambda r:Q(r['first_moment_exact']),children),Q(0))==Q(parent['first_moment_exact']),'exact_child_moment_compatibility')
    pl,pu=Q(parent['lower']),Q(parent['upper'])
    sl,su=sum((Q(r['lower']) for r in children),Q(0)),sum((Q(r['upper']) for r in children),Q(0))
    ck(lowergain==sl-pl and uppergain==pu-su,'split_exact_endpoint_gain_identity')
    ck(pr-radius==(lowergain+uppergain)/2 and center-pc==(lowergain-uppergain)/2,'split_radius_and_center_identities')
    # Prefix statistics of the coarse unique extremizers, with no huge enumeration.
    def prefix_y(profile,r,t,s):
      if t==0:return Q(0),Q(0)
      if t==r:return Q(s),Q(s*(s-1),2)
      if r==1:return t,Q(0)
      j,m,gamma,beta=profile
      u,v=max(0,j+1),min(s,j+m+1);count=max(0,v-u)
      mass=Q(count);first=Q(count*(u+v-1),2)
      if j<s:mass+=gamma;first+=j*gamma
      if j+m+1<s:mass+=beta;first+=(j+m+1)*beta
      return mass,first
    a,b,c=3*K,4*K,7*K//2;r=b-a;slen=c-a
    tt,zz=Q(parent['t']),Q(parent['z'])
    mismatch=[]
    for maximum in (False,True):
      mass,pos=(r-tt,Q(r*(r-1),2)-zz) if maximum else (tt,zz)
      _,profile,_=twom.minimize(a,r,mass,pos)
      yy,ii=prefix_y(profile,r,mass,slen)
      if maximum:yy,ii=slen-yy,Q(slen*(slen-1),2)-ii
      es=C*(2*yy-slen)
      et=(a+1)*es+C*(2*ii-Q(slen*(slen-1),2))
      target=(Q(children[0]['sum_exact']),Q(children[0]['first_moment_exact']))
      ck((es,et)!=target,'coarse_unique_extremizer_violates_new_original_child_moments')
      j,m,_,_=profile;k=j+m+1
      lam=6*(Q(1,(a+r)**4)-Q(1,(a+r+1)**4))
      H=(slen-j)*(slen-k) if k<slen else ((j-slen+1)*(k-slen+1) if j>=slen else (k-j)*min(slen-j,k-slen+1))
      certificate=lam*H*abs(target[0]-es)/2
      Hfirst=Q((slen-j)*(slen-k),slen) if k<slen else (Q((j-slen+1)*(k-slen+1),slen-1) if j>=slen and slen>1 else (Q(k-j)/max(Q(k,k-slen+1),Q(j,slen-j)) if j<slen<=k else Q(0)))
      local_first_mismatch=abs(target[1]-et-(a+1)*(target[0]-es))
      first_certificate=lam*Hfirst*local_first_mismatch/2
      delta_mass=target[0]-es
      delta_position=target[1]-et-(a+1)*delta_mass
      joint_certificate=None
      if j<slen<=k:
        joint_certificate=lam*((k-slen+1)*abs(delta_position-j*delta_mass)+(slen-j)*abs(k*delta_mass-delta_position))/2
        ck(joint_certificate>=max(certificate,first_certificate),'joint_chord_certificate_dominates_both_separate_bounds')
      actual_gain=uppergain if maximum else lowergain
      if joint_certificate is not None:
        ck(0<joint_certificate<=actual_gain,'joint_chord_certificate_below_actual_gain')
      ck(0<certificate<=actual_gain,'quantitative_chord_mismatch_lower_certificate')
      ck(0<first_certificate<=actual_gain,'quantitative_local_first_mismatch_lower_certificate')
      mismatch.append({'quantitative_lambda':str(lam),'quantitative_H':str(H),'quantitative_Hfirst':str(Hfirst),'joint_gain_lower':None if joint_certificate is None else str(joint_certificate),'parent_crosses_cut':j<slen<=k,'j':str(j),'k':str(k),'cut_local':str(slen),'local_first_mismatch':str(local_first_mismatch),'quantitative_first_gain_lower':str(first_certificate),'quantitative_gain_lower':str(certificate),'actual_gain':str(actual_gain),'kind':'maximum' if maximum else 'minimum','coarse_left_sum':str(es),'coarse_left_first':str(et),'actual_left_sum':str(target[0]),'actual_left_first':str(target[1])})

    deps=['r769/subdivide_9k4.json','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r535/centered_tail.py','r753/block_moment.py','r766/two_moment_acquisition.json','r758/fixed_sum_envelope.py','r751/right128.json','r766/degree_four_moments.py','r765/two_moment_envelope.py']
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
      'observed_readonly_source':'4f840b7b61e5530be1d4e0797d2fc6325e1522e5','moments_exact':{k:str(v) for k,v in vals.items()},'new_cutoffs':1,'new_log_grid_nodes':0,'Euclidean_depths':depths,'actual_W_acquired':True,'labels':labels,'cutoffs':list(map(str,cuts)),'blocks':rows,
      'local_budget':base_m['local_budget'],'global_budget':base_m['global_budget'],'remaining_radius_exact':str(rem),'raw_interval_exact':list(map(str,[low,high])),
      'intersection_bounds_exact':list(map(str,[il,ih])),'intersection_center_exact':str(center),'intersection_radius_exact':str(radius),
      'prior_center_exact':str(pc),'prior_radius_exact':str(pr),'center':outward(aa(center)),'radius':outward(aa(radius)),'center_shift':outward(aa(center-pc)),
      'radius_saving':outward(aa(pr-radius)),'saving_percent':outward(aa(100*(pr-radius)/pr)),
      'all_twenty_original_components':old['all_twenty_original_components'],'all_retained_centers':heads,'all_retained_radii':radii,'replaced_slots':old['replaced_slots'],
      'complete_parent_level_bounds':[outward(level.lower()),outward(level.upper())],'anchor_rows':anchors,'requested_band':['509461/1000000','509695/1000000'],'requested_band_certified':target_ok,'conditional_target_band':['509461/1000000','509695/1000000'] if target_ok else ['50946/100000','509696/1000000'],'conditional_target_gap_upper':str(Q(509695,1000000)-Q(509461,1000000)) if target_ok else '59/250000',
      'literal_N':old['literal_N'],'gap_barrier_retained':old['gap_barrier_retained'],'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,'both_anchored_errors_retained':True,
      'universal_prefix_validity_verified':False,'physical_realization_verified':False,'fresh_supplier_to_current_Lean_linkage_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,
      'split_parent_interval':list(map(str,[pl,pu])),'split_child_interval':list(map(str,[sl,su])),'coarse_extremizer_mismatches':mismatch,'radius_gain_identity_exact':str((lowergain+uppergain)/2),'prior_remaining_radius_exact':str(oldrem),'complete_lower_gain_exact':str(lowergain),'complete_upper_gain_exact':str(uppergain),'checks':dict(COUNTS),'total_checks':sum(COUNTS.values())}
    (HERE/'subdivide_7k2.json').write_text(json.dumps(result,indent=2)+'\n')
    print('CHECKS',result['total_checks'],'DEPTHS',depths,'SAVING_PERCENT',aa(100*(pr-radius)/pr).str(40))
    print('TARGET_BAND_CERTIFIED',target_ok)
    print('CENTER',aa(center).str(45),'RADIUS',aa(radius).str(45),'SHIFT',aa(center-pc).str(40))
    print('LEVEL',level.lower().str(45),level.upper().str(45))
    for row in anchors:print('ANCHOR',row['v'],arb(row['lower']).str(35),arb(row['upper']).str(35))

if __name__=='__main__': main()
