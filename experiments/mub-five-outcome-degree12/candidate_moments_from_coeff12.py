import sys,json,pathlib
from math import gcd
import compressed_affine as ca
root=pathlib.Path(__file__).resolve().parent
d=json.load(open(root/'candidate_coeffs12.json'))
ca.keys={tuple(tuple(z) for z in w):i for i,w in enumerate(d['keys'])}
CI=list(map(int,d['nums']));den=int(d['den'])
assert len(ca.keys)==len(CI)==8250 and CI[0]==den>0
def decode(q):
 out=[]
 while q>1:
  j=q&31;q>>=5;out.append(((j-1)//4,(j-1)%4+1))
 assert q==1
 return tuple(reversed(out))
allmom={}
for b in range(5):
 keys=[decode(int(z)) for z in open(root/f'seckeys{b}.txt')]
 vals=[]
 for w in keys:
  if w not in allmom:allmom[w]=sum(c*CI[j] for j,c in ca.coeff(w))
  vals.append(allmom[w])
 assert all(abs(v)<=den for v in vals) and len(ca.keys)==8250
 gg=gcd(den,*vals);dd=den//gg;vv=[v//gg for v in vals]
 print('block',b,'moments',len(vals),'den bits',dd.bit_length(),flush=True)
 json.dump({'den':str(dd),'nums':list(map(str,vv))},open(root/f'exactmom12_{b}.json','w'))
assert len(allmom)==162603
print('PASS exact unitary moment bounds, all actual sector keys',len(allmom),flush=True)
