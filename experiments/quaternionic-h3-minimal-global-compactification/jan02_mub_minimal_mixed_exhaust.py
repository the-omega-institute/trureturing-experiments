from jan02_mub_compact_mixed import *
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from hashlib import sha256
import gzip,base64
def refine(item):
    box,signs=item
    v=[I(I(a).l,I(b).h) for a,b in box]
    count=Counter();rem=[]
    for s in signs:
        try:g=cgates(*v,s,mixed_only=True)
        except ValueError:g=None
        if g:count[g]+=1
        else:rem.append(s)
    return count,(box,rem) if rem else None
def main():
    from verify import raw, decode_mask
    data=decode_mask(raw('depth18.mask.gz.b64'))
    assert sha256(data).hexdigest()=='82137a8f30212882bde11a23eadf1a5f97fa1ffb75809065cd710c582be53444'
    items=[]
    for line in data.decode().splitlines():
        i,j,k,m=map(int,line.split(','))
        box=[(Fraction(i,64),Fraction(i+1,64)),(Fraction(j,64),Fraction(j+1,64)),(Fraction(12*k,320),Fraction(12*(k+1),320))]
        signs=[(1,a,b) for bit,(a,b) in enumerate(product((-1,1),repeat=2)) if m>>bit&1]
        items.append((box,signs))
    assert len(items)==44193 and sum(len(s) for _,s in items)==89503
    count=Counter();bad=[];ts=time.monotonic()
    with ProcessPoolExecutor(max_workers=8) as ex:
        for idx,(cc,bb) in enumerate(ex.map(refine,items,chunksize=50)):
            count.update(cc)
            if bb:bad.append(bb)
            if (idx+1)%5000==0:print(idx+1,count,'bad',len(bad),'s',time.monotonic()-ts,flush=True)
    out=[]
    for box,s in bad:
        ints=[a*64/(Fraction(12,5) if j==2 else 1) for j,(a,b) in enumerate(box)]
        assert all(z.denominator==1 and 0<=z<64 for z in ints)
        mask=sum(1<<((a==1)*2+(b==1)) for _,a,b in s)
        out.append([*map(int,ints),mask])
    out.sort()
    assert len({tuple(z[:3]) for z in out})==len(out)
    text='\n'.join(','.join(map(str,z)) for z in out)+'\n'
    assert len(out)==0 and sum(count.values())==89503 and count['mixedBargmann']==89503
    assert sha256(text.encode()).hexdigest()=='01ba4719c80b6fe911b091a7c05124b64eeece964e09c058ef8f9805daca546b'
    print('FINAL',count,'bad',len(out),'signs',sum(z[3].bit_count() for z in out),'SHA256',sha256(text.encode()).hexdigest(),'s',time.monotonic()-ts,flush=True)
if __name__=='__main__':main()
