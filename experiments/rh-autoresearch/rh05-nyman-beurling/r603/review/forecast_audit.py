"""Price the next same-source repair without evaluating any future node."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k):assert x,k;COUNT[k]+=1
def b(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(x):return x.str(150,more=True)
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def main():
 ctx.prec=1664
 source=read(HERE/'independent_source.json');inp=read(ROOT/'r519/input.json')
 helper=load('r603_independent_forecast',ROOT/'r590/review/independent_checks.py')
 A,S=int(inp['A']),int(inp['S']);aa=b(Q(int(inp['a_num']),int(inp['a_den'])))
 C2,C3=helper.discrepancy(A,S,2**440);mu=arb(1)/(6*arb(S)**2)
 def left(M):
  t=(-arb(M)/90).exp();return mu*t/2+b(C2)*t*t/(2*arb(1).exp())+abs(aa)*b(C3)*t**3/18
 n0=arb(2**432+1)
 def tail(J):
  t=(arb(J)/90).exp();ck(n0*t>3,'tail_monotonic_domain')
  return (b(C2)+abs(aa)*b(C3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 ck(left(27300).overlaps(arb(source['error_components']['left'])),'retained_left_reproduced')
 ck(tail(-26701).overlaps(arb(source['error_components']['omitted_r602_cutoff_increment'])),'retained_tail_reproduced')
 M=27300
 while not left(M)<arb('1e-264'):M+=1
 J=-26701
 while not tail(J)<arb('1e-267'):J+=1
 ck(left(M-1)>arb('1e-264') and left(M)<arb('1e-264'),'minimal_left_endpoint')
 ck(tail(J-1)>arb('1e-267') and tail(J)<arb('1e-267'),'minimal_cutoff_endpoint')
 er=dict(source['error_components']);er['left']=st(left(M));er['omitted_r602_cutoff_increment']=st(tail(J))
 rad=sum((arb(v).upper() for v in er.values()),arb(0))
 p573=read(ROOT/'r573/incremental_source.json');p591=read(ROOT/'r591/refined_source.json')
 # Rebuild retained components directly, with future precision targets represented
 # only by their required radii. Old uncertain aggregates are not subtracted.
 other=arb(read(ROOT/'r586/precise_grid.json')['finite_grid_enclosure'])
 other+=(arb(p573['parts']['overlap_difference'])+arb(p573['parts']['old_right']))/90
 other+=arb(source['replacement_r587_extension'])+arb(read(ROOT/'r602/refined_source.json')['repaired_r588_correction'])
 for n in (593,594,595,596,601,602):other+=arb(read(ROOT/f'r{n}/refined_source.json')['correction'])
 for v in read(ROOT/'r597/refined_source.json')['replacement_corrections'].values():other+=arb(v)
 other+=arb(source['correction'])
 future_finite=other.rad()+4*arb('1e-300')
 ck(future_finite<arb('5.553e-271'),'prospective_retained_finite_radius')
 out={'scope':'independent prospective source budget; future nodes and signs not acquired','program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'minimum_precision':1536,'future_component_radius_targets':'each <=1e-300','R573_repair':{'K_bits':400,'first':-24600,'last':-22805,'nodes':1796},'R591_repair':{'old_bits':400,'new_bits':408,'first':-24659,'last':-24626,'nodes':34},'new_left':{'K_bits':440,'first':-M,'last':-27301,'nodes':M-27300,'target':'1e-264','tail':st(left(M))},'new_cutoff_recovery':{'old_bits':432,'new_bits':440,'first':-26700,'last':J,'nodes':J+26701,'target':'1e-267','tail':st(tail(J))},'total_nodes':1830+M-27300+J+26701,'prospective_retained_finite_radius':st(future_finite),'prospective_analytic_radius':st(rad),'prospective_complete_radius_before_new_arithmetic_serialization':st(rad+future_finite),'both_fixed_T0_equations_literal_N_preserved':True,'future_child_sign_claimed':False,'original_pair_exclusion_claimed':False,'owner_r603_read':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'forecast_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
