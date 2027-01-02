import json,pathlib
from collections import Counter
root=pathlib.Path(__file__).resolve().parent
expected=[[0,84,480],[3,39,417],[2,22,332],[0,15,226],[0,0,100]]
for b in range(5):
 D=json.load(open(root/f'wordquot12_{b}.json')); C=Counter(len(D['words'][int(i)]) for i in D['piv'])
 assert sum(v for k,v in C.items() if k<=2)==0
 for d in [3,4,5]:
  E=json.load(open(root/f'wordquot{2*d}_{b}.json'))
  assert E['words']==[w for w in D['words'] if len(w)<=d]
  r=sum(v for k,v in C.items() if k<=d)
  assert r==E['rank']==expected[b][d-3]
  print('PASS filtered null rank',b,d,r)
print('PASS all 15 exact filtered quotient ranks')
