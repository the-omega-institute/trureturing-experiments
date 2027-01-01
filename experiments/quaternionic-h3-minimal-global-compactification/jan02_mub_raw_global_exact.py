from jan02_mub_raw_chart_exact import *
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from hashlib import sha256
def cheap(box):
 theta,l,s,t=[I(I(a).l,I(b).h) for a,b in box]
 if l.l+s.l>=S:return 'supportX'
 x,k,v,mu,Ha,Hb=stats(theta,l,s)
 if Ha.h<0 or Hb.h<0:return 'HeronX'
 if (Ha+Hb-k**2).h<=0:return 'minXsum'
 if (k**2*v**2+3*k*mu*(1-k**2-2*v)+12*mu**2).h<=0:return 'minXproduct'
 return None
def check(item):
 i,j,k,t,n,lev=item
 box=[(F(a,n),F(a+1,n)) for a in (i,j,k,t)]
 g=cheap(box)
 if not g:
  try:g=chart(box,lev=lev,y_lev=lev)
  except (ValueError,ZeroDivisionError):g=None
 return (i,j,k,t,g)
def main(n=8,lev=5):
 count=Counter();bad=[];ts=time.monotonic()
 todo=[(i,j,k,t,n,lev) for i,j,k,t in product(range(n),repeat=4)]
 with ProcessPoolExecutor(max_workers=8) as ex:
  for m,(i,j,k,t,res) in enumerate(ex.map(check,todo,chunksize=32)):
   if res:count[res]+=1
   else:bad.append((i,j,k,t))
   if (m+1)%500==0:print(m+1,count,'bad',len(bad),'s',time.monotonic()-ts,flush=True)
 text='\n'.join(','.join(map(str,x)) for x in sorted(bad))+'\n'
 if n==8 and lev==5:
  assert len(bad)==2280
  assert sha256(text.encode()).hexdigest()=='010020f1725ff20e18678c3a81ac973e1c5d928ba0a5f84843d0449e05a09d9f'
  assert text==(Path(__file__).resolve().parent/'jan02_mub_raw_global_residual_8.csv').read_text()
 print('FINAL',n,lev,count,'bad',len(bad),'SHA256',sha256(text.encode()).hexdigest(),'s',time.monotonic()-ts,flush=True)
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 8,int(sys.argv[2]) if len(sys.argv)>2 else 5)
