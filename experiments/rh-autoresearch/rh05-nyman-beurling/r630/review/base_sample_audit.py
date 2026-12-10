"""Independent scalar base-grid samples and paired-expression algebra audit.

The full base remains the owner's directed acquisition; samples do not prove it.
"""
from pathlib import Path
from fractions import Fraction as Q
from importlib.util import spec_from_file_location,module_from_spec
from flint import arb,ctx
import hashlib,json,sys
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
rd=lambda p:json.loads(p.read_text())
def load(n,p):
 s=spec_from_file_location(n,p);m=module_from_spec(s);s.loader.exec_module(m);return m
scalar=load('scalar_sample_r630',ROOT/'r501/review/scalar_flatten.py')
owner=load('paired_sample_r630',HERE.parent/'recover_carrier.py')
import sympy as sy
l,x,W,B,a,kee,kex=sy.symbols('l x W B a kee kex')
f=2*l*x+2*kex-a*(l*l+kee)
diff=2*(W*x+l*B+W*B)-a*(2*l*W+W*W)
assert sy.expand(f.subs({l:l+W,x:x+B})-f-diff)==0
# Derive the i=0 scalar term from its mixed and pure derivatives.
le,lx,ree,rex=sy.symbols('le lx ree rex')
l,x=sy.symbols('l x')
i0=((l*l+kee)*x+2*l*kex+rex)-(l*x+kex)+x/6-a*(l**3+3*l*kee+ree-sy.Rational(3,2)*(l*l+kee)+l/2)/3
paired=(l*l+kee-l+sy.Rational(1,6))*x+(2*l-1)*kex+rex-a*(l**3+3*l*kee+ree-sy.Rational(3,2)*(l*l+kee)+l/2)/3
assert sy.expand(i0-paired)==0
ctx.prec=2048
inp=rd(ROOT/'r519/input.json');A,S=int(inp['A']),int(inp['S']);aa=arb(int(inp['a_num']))/int(inp['a_den']);pe=owner.Paired(A,S,2**368+1,aa)
jobs=[(j,min(j+511,562)) for j in range(-22804,563,512)]
indices=[0,3,8,15,23,30,38,45]
rows=[]
for k in indices:
 first,last=jobs[k];j=(first+last)//2
 t=(arb(j)/90).exp();ind=scalar.scalar(A,S,2**368+1,aa,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())*t**3/180
 pv=pe.value(t)*t**3/180
 assert ind.overlaps(pv) and abs(ind-pv)<arb('1e-470')
 row={'block_first':first,'block_last':last,'j':j,'independent_scalar':ind.str(550,more=True),'paired':pv.str(550,more=True)}
 bp=HERE.parent/'blocks'/f'{first}_{last}.json'
 if bp.exists():
  d=rd(bp);assert d['program_sha256']==sha(HERE.parent/'recover_carrier.py')
  r=next(r for r in d['samples'] if r['j']==j)
  assert arb(r['weighted_value']).overlaps(ind) and abs(arb(r['weighted_value'])-ind)<arb('1e-320')
  row['actual_block_sample_checked']=True
 rows.append(row)
result={'program_sha256':sha(Path(__file__)),'paired_program_sha256':sha(HERE.parent/'recover_carrier.py'),'scalar_program_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),'input_sha256':sha(ROOT/'r519/input.json'),'exact_i0_algebra_checked':True,'exact_paired_interior_algebra_checked':True,'samples':rows,'samples_checked':len(rows),'scope':'independent algebra and sample audit; full-grid acquisition remains owner directed computation','physical_realization_verified':False,'Lean_acceptance_claimed':False}
(HERE/'base_sample_audit.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'algebra_checks':2,'scalar_samples_checked':len(rows),'actual_blocks_checked':sum(r.get('actual_block_sample_checked',False) for r in rows)}))
