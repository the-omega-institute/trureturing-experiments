"""Read-only source audit and pure rational supplier-radius diagnostics."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,re
B=Path(__file__).parent;O=B.parent/'r274-evidence'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
checks={};manifest=json.loads((B/'source-reuse.json').read_text())
for name in ['r274-coefficients.py','r274-square-check.py','r274-fourth-check.py']:
 old=(O/name).read_text();new=(B/name.replace('r274','r276')).read_text()
 expected=old.replace('r274','r276').replace('sq274','sq276')
 expected=expected.replace('range(1041,1057)','range(1057,1073)').replace('range(1041, 1057)','range(1057, 1073)')
 expected=re.sub(r'(?<!\d)1041(?!\d)','1057',expected)
 expected=re.sub(r'(?<!\d)1056(?!\d)','1072',expected)
 assert expected==new,name
 checks[name]='only carrier range, docstring and round artifact/module names changed'
for name in ['r274-block-square.cpp','r274-fourth-power.cpp']:
 old=(O/name).read_text();new=(B/name.replace('r274','r276')).read_text()
 assert old.replace('carrier<1041||carrier>1056','carrier<1057||carrier>1072')==new
 checks[name]='only carrier admission changed'
for name in ['r85-complete-integrals.py','paired-row-certificate.py','paired-row-diagnostics.py']:
 assert (O/name).read_bytes()==(B/name).read_bytes()
 checks[name]='byte-identical'
for name,row in manifest.items():
 assert sha(O/name)==row['source_sha256']
 assert sha(B/row['reused_as'])==row['candidate_sha256']

# Direct gate versus the separately derived lower quadratic-root comparison.
# This checks exact branch selection, degeneracies and equality; no native replay.
count=0
for p in [F(1),F(3)]:
 for r in [F(0),F(1),F(3,2),F(2),F(4)]:
  for b in range(5):
   for h in range(5):
    d=2*r*r-h;c=d*d-2*p*p*b
    if d<0 or c<0:continue
    for alpha in range(3):
     for beta in range(3):
      previous=True
      for k in range(33):
       t=F(k,4);dd=d-beta*t
       direct=dd>=0 and dd*dd>=2*p*p*(b+alpha*t)
       assert not direct or previous
       previous=direct
       if beta:
        A=beta*d+p*p*alpha
        discr=p**4*alpha**2+2*beta*d*p*p*alpha+2*beta*beta*p*p*b
        assert discr==A*A-beta*beta*c
        # beta^2*t <= A-sqrt(discr), including equality.
        root_cmp=A-beta*beta*t>=0 and (A-beta*beta*t)**2>=discr
       elif alpha:
        root_cmp=t<=c/(2*p*p*alpha)
       else:root_cmp=True
       assert direct==root_cmp,(p,r,b,h,alpha,beta,t)
       count+=1
# Nonnegative branch guards cannot be dropped, and weak equality is admitted.
r,p,b,h,alpha,beta=F(1),F(1),0,0,0,1
def admitted(t):
 d=2*r*r-h-beta*t
 return d>=0 and d*d>=2*p*p*(b+alpha*t)
assert admitted(F(2))
assert not admitted(F(4))
assert (2*r*r-h-beta*4)**2>=2*p*p*(b+alpha*4)
count+=3
out=dict(status='pass',round=276,source_checks=checks,source_manifest_matches=True,
 carrier_range=[1057,1072],native_mathematical_kernels_unchanged=True,
 rational_interval_library_unchanged=True,paired_consumer_byte_identical=True,
 native_analytic_review={
  'signed_terms':'all 322 terms and primitive corrections 25,625,15625 retained',
  'gamma':'positive 64-term head plus lower logarithmic full-tail enclosure retained; independent 50-term log interval cross-check supplied by owner reconciler',
  'endpoints':'original left/right finite Toeplitz recurrence products retained in their noncommutative order',
  'widths':'signed-64 coefficient/product and signed-128 first-row accumulation guards retained; complete fourth-power products/chords checked against actual maximum component',
  'paired_index':'fourth_rows and residue_rows both use scalar index11*i+s; arrays zipped without independent permutation',
  'normalization':'D=2^20,P=2^28,E=4096,D^2=P*E; B rows bound integer R^2, not (R/E)^2',
  'proof':'finite Hermitian negative-eigenvalue contradiction is valid without commutation, including weak sign/quartic equality'
 },additive_radius_diagnostics=count,diagnostic_external_executables_called=False,
 Lean_verified=False,independent_full_native_replay=False,reviewer='r276_source_review',
 source_sha256=sha(Path(__file__)))
(B/'source-review.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
