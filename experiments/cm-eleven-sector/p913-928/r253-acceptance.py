"""Exact arithmetic reconciliation of complete weighted Schur CM receipts; not Lean."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math,re
B=Path(__file__).parent
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
D,E,P,n=2**20,4096,2**28,5632
delta=F(58443,524288);target=F(2057305236341,409600000000)
loss=F(1435648021,344064000)

def ceilroot(x):
    k=math.isqrt(x.numerator//x.denominator)
    k+=k*k<x
    assert k>=0 and x<=k*k and (k==0 or (k-1)**2<x)
    return k

def quartic(bb,hh):
    j=ceilroot(F(2*bb*P*P))
    k=ceilroot(F(hh+j,2))
    d=2*k*k-hh
    assert d>=0 and d*d>=2*bb*P*P
    if k:
        e=2*(k-1)**2-hh
        assert e<0 or e*e<2*bb*P*P
    return k

def logbounds(y,count):
    z=(y-1)/(y+1)
    lo=2*sum((z**(2*j+1)/(2*j+1) for j in range(count)),F())
    return lo,lo+2*z**(2*count+1)/((2*count+1)*(1-z*z))

def gamma(p):
    ss=(327680*p)**2
    head=sum((F(16*ss,(2*j+1)*((2*j+1)**2+4*ss)) for j in range(64)),F())
    y=1+F(4*ss,129**2);e=0
    while y>=2:y/=2;e+=1
    raw=head+e*logbounds(F(2),12)[0]+logbounds(y,12)[0]
    lower=F(raw*10**9//1,10**9)
    lo,hi=logbounds(y,50);l2,h2=logbounds(F(2),50)
    assert lower<head+e*l2+lo<=head+e*h2+hi<lower+F(1,10**6)
    return lower,str(head+e*l2+lo-lower)

def endpoints(s):
    out={}
    for line in s.splitlines():
        c=[v.strip().strip('$') for v in line.strip('|').split('|')]
        if not line.startswith('|') or len(c)!=6:continue
        for i in [0,3]:
            if c[i].isdigit():
                p=int(c[i]);assert p not in out
                out[p]=(F(c[i+1]),F(c[i+2]))
    return out
sq=read(B/'r253-square-certificates.json');fo=read(B/'r253-fourth-certificates.json')
run=read(B/'r253-computation-result.json')
assert sq['status']==fo['status']==run['status']=='complete'
assert sq['native_exit_code']==0 and fo['unresolved']==[]
assert sq['unresolved']==fo['refined_carriers']==list(range(913,929))
assert sha(B/'r253-square-certificates.json')==fo['square_receipt_sha256']
for report in [sq,fo]:
    for name,h in report['sources'].items():assert sha(B/name)==h,(name,h)
for step in run['steps']:assert step['exit_code']==0 and sha(B/step['source'])==step['source_sha256']
for v in read(B/'r253-native-compile.json'):
    assert v['exit_code']==0 and not v['stderr'] and sha(Path(v['command'][-3]))==v['source_sha256']
assert not (B/'r253-block-square.stderr').read_bytes()
raw=[json.loads(x) for x in (B/'r253-block-square.stdout').read_text().splitlines()]
accepted=[]
for p,s,v,r in zip(range(913,929),sq['receipts'],fo['receipts'],raw):
    assert p==s['carrier']==v['carrier']==r['carrier']
    assert all(s[k]==value for k,value in r.items())
    assert v==read(B/f'r253-fourth-p{p}.json') and not (B/f'r253-fourth-p{p}.stderr').read_bytes()
    native=read(B/f'r253-fourth-p{p}.stdout')
    assert all(v[k]==value for k,value in native.items())
    assert v['status']=='pass' and v['native_exit_code']==0
    assert v['dimension']==n and v['rounded_square_denominator']==E
    assert v['independent_rounded_square_entries']==605 and v['independent_fourth_entries']==5
    assert v['complete_weight_checks']==n and len(v['diagonal_weights'])==n
    assert min(v['diagonal_weights'])==int(v['weight_min'])>0
    assert max(v['diagonal_weights'])==int(v['weight_max'])
    bb,ww,hh,rt=map(int,[v['twice_rounded_fourth_row_upper'],v['twice_weighted_fourth_row_upper'],v['twice_residue_row_upper'],v['rounded_square_norm_root']])
    best=min(bb,ww)
    assert [bb,ww,best]==[v['unweighted_fourth_B'],v['weighted_fourth_B'],v['best_fourth_B']]
    assert 2*(rt-1)**2<bb<=2*rt*rt and 0<=best<=bb
    assert 0<hh<3*n*P<2**63
    maxq,maxr=int(s['max_coefficient_component']),int(v['max_rounded_square_component'])
    assert 512**2*11*maxq**2<2**62 and 99*6*512*11*maxq**2<2**63
    assert 8*n*n*maxr**2<2**61 and 8*n*n*maxr**2*int(v['weight_max'])<2**126
    weightupper=ceilroot(F(2*n*maxr**2))
    assert int(v['weight_max'])<=max(1,weightupper)
    staged=ceilroot(F(rt*P)+F(hh,2))
    unweighted=quartic(bb,hh);weighted=quartic(best,hh)
    assert weighted<=unweighted<=staged
    assert weighted==v['weighted_quartic_k'] and staged==v['staged_chord_k']
    uniform=ceilroot((F(rt,E)+F(99*n-29,70*E))*D*D)
    conservative=ceilroot(F(rt+2*n,E)*D*D)
    assert staged<uniform<conservative
    lower,margin=gamma(p);C=F(weighted,D)+delta
    matching=lower/2-C
    assert matching>target and matching==F(v['matching_lower'])
    assert lower==F(v['Gamma_lower'])==F(s['Gamma_lower'])
    assert C==F(v['complete_arithmetic_norm_upper'])
    assert matching-target==F(v['strict_margin'])
    accepted.append(dict(carrier=p,B=bb,weighted_B=ww,best_B=best,H_chord=hh,
      k=weighted,unweighted_quartic_k=unweighted,staged_chord_k=staged,
      uniform_k=uniform,conservative_k=conservative,
      weight_only_gain=unweighted-weighted,quartic_only_gain=staged-unweighted,
      Gamma_lower=str(lower),Gamma_strict_margin=margin,norm_upper=str(C),matching_lower=str(matching)))
prior=read(B/'r253-prior-publication.json')
pairs={};snapshots={}
for rel,h in prior['files'].items():
    path=B/('prior-'+rel.replace('/','_')+'.snapshot')
    assert sha(path)==h;snapshots[rel]=h
    if rel.endswith('endpoints.md'):
        ps=endpoints(path.read_text());assert set(ps)==set(range(2,913))
        if pairs:assert ps==pairs
        pairs=ps
rowpat=r'^\| \$([0-9]+)\\le p\\le([0-9]+)\$ \| \$([0-9]+)\$ \| \$\(([0-9]+),([0-9]+)\)\$ \| \$([0-9]+/[0-9]+)\$ \| \$([0-9]+/[0-9]+)>([0-9]+(?:/[0-9]+)?)\$ \|$'
for lang in ['zh','en']:
    text=(B/f'prior-books_omega-unification_{lang}_appendix-b-cm-five-sector.md.snapshot').read_text()
    rows=re.findall(rowpat,text,re.M);assert len(rows)==64
    for lo,hi,p,_,__,matching,mixed,display in rows:
        m,q=min((lp/2-cp,q) for q,(lp,cp) in pairs.items() if int(lo)<=q<=int(hi))
        assert (m,q)==(F(matching),int(p)) and m-loss==F(mixed)>F(display)
minimum,carrier=min((F(v['matching_lower']),v['carrier']) for v in accepted)
original=min((lp/2-cp,p) for p,(lp,cp) in pairs.items())
assert original==(target,3)
for v in accepted:pairs[v['carrier']]=(F(v['Gamma_lower']),F(v['norm_upper']))
assert len(pairs)==927 and min((lp/2-cp,p) for p,(lp,cp) in pairs.items())==original
prefix=target-loss;assert prefix==F(7312209438161,8601600000000)>F(17,20)
floor=minimum-loss
report=dict(status='pass',accepted=accepted,minimum_carrier=carrier,
  matching_minimum=str(minimum),band_mixed_floor=str(floor),
  prefix_minimum=3,prefix_floor=str(prefix),crossing_loss=str(loss),
  prior_pairs_preserved=911,prior_interval_conclusions_checked=64,
  new_pairs=16,all_positive_pairs=927,remaining_positive_blocks=149999-928,
  prefix_dimension=2*927*n,with_unit_dimension=2*928*n,
  strict_weight_improvements=sum(v['weight_only_gain']>0 for v in accepted),
  weight_gain_numerators=[v['weight_only_gain'] for v in accepted],
  quartic_gain_numerators=[v['quartic_only_gain'] for v in accepted],
  snapshots=snapshots,manual_Lean_verified=False)
(B/'r253-acceptance.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in ['accepted','snapshots']},indent=2))
