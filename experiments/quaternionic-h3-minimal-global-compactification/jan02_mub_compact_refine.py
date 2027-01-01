from jan02_mub_compact_fast import *
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import hashlib
def refine(item):
    box,signs=item
    todo=[(box,signs,15)];n=0;count=Counter();bad=[]
    while todo:
        box,signs,depth=todo.pop();n+=1
        v=[I(I(a).l,I(b).h) for a,b in box]
        g=just_domain(*v);rem=[]
        if g:count[g]+=len(signs)
        else:
            for s in signs:
                try:g=cgates(*v,s,phase=depth>=17)
                except ValueError:g=None
                if g:count[g]+=1
                else:rem.append(s)
        if rem:
            if depth==18:bad.append((box,rem))
            else:
                idx=(depth-15)%3
                a,b=box[idx];m=(a+b)/2
                left=box.copy();right=box.copy();left[idx]=(a,m);right[idx]=(m,b)
                todo.append((right,rem,depth+1));todo.append((left,rem,depth+1))
    return n,count,bad
def main(input_path='/tmp/jan02_mub_compact_residual_depth15.csv', output_path='/tmp/jan02_mub_compact_residual_depth18.csv'):
    data=Path(input_path).read_bytes()
    assert hashlib.sha256(data).hexdigest()=='5dc112818779d75e1cc621935268b4bfbb06cb1b1fc062732b22a3302ef0e556'
    items=[]
    for line in data.decode().splitlines():
        i,j,k,m=map(int,line.split(','))
        box=[(Fraction(i,32),Fraction(i+1,32)),(Fraction(j,32),Fraction(j+1,32)),(Fraction(12*k,160),Fraction(12*(k+1),160))]
        signs=[(1,a,b) for bit,(a,b) in enumerate(product((-1,1),repeat=2)) if m>>bit&1]
        items.append((box,signs))
    assert len(items)==6206 and sum(len(s) for _,s in items)==13847
    n=0;count=Counter();bad=[];ts=time.monotonic()
    with ProcessPoolExecutor(max_workers=6) as ex:
        for idx,(nn,cc,bb) in enumerate(ex.map(refine,items,chunksize=20)):
            n+=nn;count.update(cc);bad.extend(bb)
            if (idx+1)%500==0:print(idx+1,n,count,'bad',len(bad),'s',time.monotonic()-ts,flush=True)
    out=[]
    for box,s in bad:
        ints=[a*64/(Fraction(12,5) if j==2 else 1) for j,(a,b) in enumerate(box)]
        assert all(z.denominator==1 and 0<=z<64 for z in ints)
        assert all((b-a)*64==(Fraction(12,5) if j==2 else 1) for j,(a,b) in enumerate(box))
        mask=sum(1<<((a==1)*2+(b==1)) for _,a,b in s)
        out.append([*map(int,ints),mask])
    out.sort()
    assert len({tuple(z[:3]) for z in out})==len(out)
    text='\n'.join(','.join(map(str,z)) for z in out)+'\n'
    Path(output_path).write_text(text)
    print('FINAL',n,count,'bad',len(out),'signs',sum(z[3].bit_count() for z in out),'SHA256',hashlib.sha256(text.encode()).hexdigest(),'s',time.monotonic()-ts,flush=True)
if __name__=='__main__':main()
