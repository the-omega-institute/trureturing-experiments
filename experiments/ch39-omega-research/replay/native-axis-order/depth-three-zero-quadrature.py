"""Exact all-ray quadrature for the depth-three total ambiguity frequency."""
from collections import Counter,defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path
from flint import acb,arb,ctx

mul=run_path(str(Path(__file__).with_name("even-depth-frame-harmonics.py")))["multiply"]
primes=(2,3,5,7,11,13)
def canon(v):
 return tuple(v) if next(x for x in v if x)>0 else tuple(-x for x in v)
def endpoint(bits):
 q=(1,0,0,0)
 for k in range(3):
    g=(1,*(1-2*((bits>>(3*k+j))&1) for j in range(3)))
    q=mul(g,q)
 return canon(q)
units=[endpoint(n) for n in range(512)]
def classify(l,r):
 left_half=abs(l[0])==4
 right_half=abs(r[0])==4
 if not left_half and not right_half:return ('inactive',)
 if left_half and right_half:return ('hh',)+canon(l[1:]+r[1:])
 axis,other,side=(r,l,'right') if left_half else (l,r,'left')
 if axis[0]:return ('constant',)
 idx,= (i for i,n in enumerate(axis[1:]) if n)
 return (side,idx)+canon(other[1:])
def gate(y,logs):
 words=[0,0]
 for j,log in enumerate(logs):
  side,ax=divmod(j,3)
  for k in range(3):
   c=((2**k)*y*log).cos()
   assert c>0 or c<0
   if c<0:words[side]|=1<<(3*k+ax)
 return tuple(words)
def rules(precision,quotas):
 ctx.prec=precision
 logs=[arb(p).log() for p in primes]
 counts=Counter()
 wordlog=[]
 observed=defaultdict(list)
 labels=[]
 previous=arb(0)
 support=None
 equal=None
 for first in range(1,2049,128):
  for idx,zero in enumerate(acb.zeta_zeros(first,128),first):
    assert zero.real==arb(1)/2 and zero.imag>previous
    previous=zero.imag
    words=gate(zero.imag,logs)
    wordlog.append(words)
    key=classify(units[words[0]],units[words[1]])
    labels.append(key)
    counts[key]+=1
    observed[key].append(idx)
    if support is None and len(counts)==len(quotas):
      support=(idx,key)
    if all(counts[k]>=q for k,q in quotas.items()):
      equal=(idx,key)
      break
  if equal:break
 assert support==(332,('hh',4,4,4,4,4,4))
 assert equal==(1116,('right',1,4,4,-4))
 selected={k:indices[:quotas[k]] for k,indices in observed.items()}
 assert len({i for a in selected.values() for i in a})==512
 assert len(set(labels[:331]))==57 and len(set(labels[:332]))==58
 counts_before=Counter(labels[:1115])
 assert [k for k,q in quotas.items() if counts_before[k]<q]==[equal[1]]
 assert counts_before[equal[1]]==5 and quotas[equal[1]]==6
 weighted={indices[0]:Fraction(quotas[k],512) for k,indices in observed.items()}
 equal_indices=sorted(i for indices in selected.values() for i in indices)
 assert len(weighted)==58 and sum(weighted.values())==1
 return wordlog,weighted,equal_indices

def main():
 targets=Counter()
 sides=Counter(units)
 for l,n in sides.items():
  for r,m in sides.items():targets[classify(l,r)]+=n*m
 assert sum(targets.values())==64**3 and len(targets)==58
 quotas={key:n//512 for key,n in targets.items()}
 assert all(512*quotas[key]==n for key,n in targets.items())
 assert Counter(quotas.values())=={6:24,9:32,48:1,32:1}
 low=rules(150,quotas)
 high=rules(220,quotas)
 assert low==high
 print("1116 distinct positive ordinates and all 20088 signs checked at 150 and 220 bits")
 print("58 positive nodes from the first 332; 512 equal-weight nodes from the first 1116")
if __name__=='__main__':main()
