import json,sys
from fractions import Fraction as F
from math import lcm
p=str(__import__('pathlib').Path(__file__).resolve().parent)+'/';b=int(sys.argv[1]);d=json.load(open(p+f'symsectors12_{b}.json'))
with open(p+f'sectorin{b}.txt','w') as f:
 W=d['words'];print(len(W),file=f)
 for w in W:print(len(w),*(4*s+a for s,a in w),file=f)
 print(len(d['sectors']),file=f)
 for sec in d['sectors']:
  den=lcm(*(F(a).denominator for poly in sec['polys'] for i,r,im in poly for a in [r,im]))
  print(len(sec['basis']),den,file=f)
  for i,poly in zip(sec['basis'],sec['polys']):
   print(i,len(poly),*(v for j,r,im in poly for v in (j,int(F(r)*den),int(F(im)*den))),file=f)
