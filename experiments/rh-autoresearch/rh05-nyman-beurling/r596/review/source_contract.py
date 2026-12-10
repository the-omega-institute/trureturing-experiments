"""Exact fixed-input phase/coefficient audit, without source evaluation."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def main():
 p=ROOT/'r519/input.json';d=json.loads(p.read_text());y=Q(int(d['y_num']),int(d['y_den']))
 a=Q(int(d['a_num']),int(d['a_den']))
 assert (d['b'],d['d'],d['sigma'])==(1000,2001,1)
 assert y-y.numerator//y.denominator==Q(int(d['A']),int(d['S']))
 assert a==-2*(1/(y+Q(1,1000))+1/(y+Q(2,2001)))
 assert -1<a<0
 assert hashlib.sha256(p.read_bytes()).hexdigest()=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
 out={'scope':'fixed physical coefficient and Bernoulli phase only; no Lean',
  'input_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'checks':5,'pass':True}
 (HERE/'source_contract.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out))
if __name__=='__main__':main()
