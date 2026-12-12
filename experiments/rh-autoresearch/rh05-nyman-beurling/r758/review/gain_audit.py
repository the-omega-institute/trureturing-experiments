"""Supplement: even-block gain bounds and unchanged dense anchor signs.

This starts only after the independent fixed-sum result was sealed. No new
cutoff or log-grid node is acquired. It does not alter the sealed review.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info[:2]==(3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
sp=spec_from_file_location('sealed_review',HERE/'fixed_sum_review.py');r=module_from_spec(sp);sp.loader.exec_module(r)
sp=spec_from_file_location('producer_after_seal',HERE.parent/'fixed_sum_envelope.py');p=module_from_spec(sp);sp.loader.exec_module(p)
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def rd(p):return json.loads((ROOT/p).read_text())

def finite_gain():
    for n in range(1,100):
        delta=r.weight(n)-r.weight(n+1)
        ck(Q(6,(n+2)**4)<delta<Q(6,n**4),'exact_second_difference_between_integrand_extrema')
    for a in range(5):
      for m in range(1,9):
        b=a+2*m
        for cap in [Q(1),Q(3,2)]:
          for j in range(m+1):
            for alpha in [Q(0),Q(1,7),Q(1,2),Q(6,7)]:
              if j==m and alpha:continue
              delta=j+alpha
              for sign in [-1,1]:
                S=sign*2*cap*delta
                lo,hi,*_=r.box(a,b,cap,S)
                med=cap*sum((abs(r.weight(n)-r.weight(a+m)) for n in range(a+1,b+1)),Q(0))
                G=med-(hi-lo)/2
                pairs=sum((r.weight(a+m-i+1)-r.weight(a+m+i) for i in range(1,j+1)),Q(0))
                # No d_0 is even evaluated at a=0 and j=m.
                if alpha:pairs+=alpha*(r.weight(a+m-j)-r.weight(a+m+j+1))
                ck(G==cap*pairs,'exact_even_block_pair_expansion_all_boundaries')
                charge=j*j+alpha*(2*j+1)
                ck(charge==delta*delta+alpha*(1-alpha),'exact_total_difference_charge')
                L=max(a+1,a+m-j);U=a+m+j+2
                lower=6*cap*charge/U**4;upper=6*cap*charge/L**4
                ck(lower<=G<=upper,'exact_finite_gain_bounds_including_full_fill_a_zero')
                ck(p.saving_bounds(a,b,cap,S)==(lower,upper),'producer_saving_bounds_match_independent_expansion')
                ck(p.envelope(a,b,cap,S)==(lo,hi),'producer_box_matches_independent_extrema')

def main():
    finite_gain();ctx.prec=20000
    new=json.loads((HERE/'fixed_sum_review.json').read_text());old=rd('r757/review/u_split_review.json')
    charts=old['physical_consumer']['full_original_chart'];D,E,P,R=map(int,[charts['D60'],charts['E'],charts['P'],charts['R0']])
    x=lambda v:(P*v+R)/(D*v+E);x0=x(Q(1))
    inp=rd('r519/input.json');yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(rd('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    wc0=arb(rd('r519/smooth.json')['original_window_coordinate'])
    mlo,mhi=Y-1-5/Y,Y+1+5/Y;eps=aa(Q(1,10**300))
    oldF=old['physical_consumer']['intersected_reference_F']
    flo,fhi=arb(oldF['lower']),arb(oldF['upper'])
    rows=[]
    for rec in new['anchor_rows']:
      v=Q(rec['v']);point=x(v);d=point-x0;da=aa(d)
      ck(d==(1-v)/((D*v+E)*(D+E))>0,'old_same_full_denominator_chart_displacement')
      ck(-1<wc0+Y*aa(point-yc)<1 and 0<da<arb(1)/2,'old_dense_anchor_same_W')
      omega=da*(arb(3)/2-da.log());low=flo+mlo*da-omega-eps;high=fhi+mhi*da+omega+eps
      sgn=1 if low>0 else -1 if high<0 else 0
      ck(sgn==rec['sign'],'all_dense_anchor_signs_already_supported_by_r757')
      rows.append({'v':str(v),'old_lower':r.h.outward(low.lower()),'old_upper':r.h.outward(high.upper()),'old_sign':sgn,'new_sign':rec['sign']})
    pos=[Q(z['v']) for z in rows if z['old_sign']==1];neg=[Q(z['v']) for z in rows if z['old_sign']==-1]
    oldband=[max(pos),min(neg)]
    ck(list(map(str,oldband))==new['strongest_tested_band'],'old_dense_band_identical_to_new_dense_band')
    # Preserve actual current source comparisons without reading changing outputs.
    cap=Q(new['local_budget']['C2'])
    for z in new['blocks']:
      a,b=int(z['a']),int(z['b']);S=Q(z['S']);G=Q(z['radius_saving'])
      lower,upper=p.saving_bounds(a,b,cap,S)
      ck(lower<=G<=upper,'all_actual_even_block_gain_bounds')
      ck(p.envelope(a,b,cap,S)==(Q(z['lo']),Q(z['hi'])),'all_actual_producer_block_envelopes_match_sealed_independent_result')
    target=HERE/'gain_audit.json'
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),
      'sealed_review_source_sha256':sha(HERE/'fixed_sum_review.py'),'sealed_review_result_sha256':sha(HERE/'fixed_sum_review.json'),
      'producer_source_sha256':sha(HERE.parent/'fixed_sum_envelope.py'),
      'even_gain_formula_accepted':True,'alpha_term_omitted_at_full_fill':True,
      'all_dense_anchor_signs_already_supported_by_r757':True,'old_dense_band':list(map(str,oldband)),
      'old_dense_gap':str(oldband[1]-oldband[0]),'rows':rows,'new_cutoffs':0,'new_log_grid_nodes':0,
      'Lean_acceptance_claimed':False,'original_pair_excluded':False,
      'checks':dict(C),'total_checks':sum(C.values())}
    target.write_text(json.dumps(result,indent=2)+'\n')
    print('EXIT0',result['total_checks'],'OLD_DENSE_BAND',result['old_dense_band'],flush=True)
    for v in [Q(5091,10000),Q(10201,20000),*oldband]:
      z=next(z for z in rows if Q(z['v'])==v)
      print('OLD_ANCHOR',v,z['old_sign'],arb(z['old_lower']).str(30),arb(z['old_upper']).str(30),flush=True)
    print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(target),flush=True)
if __name__=='__main__':main()
