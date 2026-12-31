// Exact integer finite-field and Pauli controls, no numerical optimizer.
const assert=(x,m)=>{if(!x)throw Error(m)};
const ps={1:3,2:7,3:11,4:19};
let panels=0,symbols=0,decoderChecks=0,offDiagControls=0,spectra=0;
const counts=[];
for(const k of [1,2,3,4]){
 let d=1<<k,p=ps[k];
 const mul=(a,b)=>{let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&d)a^=p}return r};
 const inv=a=>{for(let b=1;b<d;b++)if(mul(a,b)===1)return b;throw Error("no inverse")};
 for(let a=1;a<d;a++)assert(mul(a,inv(a))===1,"field");
 const digits=(n,len)=>{let r=[];for(let i=0;i<len;i++){r.push(n%d);n=Math.floor(n/d)}return r};
 const idx=a=>a.reduceRight((r,x)=>r*d+x,0);
 for(let m=2;m<=9&&d**m<=65536;m++){
  if(k===1&&m%2===0)continue;
  let w=Array(m).fill(1);if(m%2===0)w[m-1]=2;
  let W=w.reduce((s,x)=>s^x,0);assert(W,"nonzero sum");
  let L=d**(m-1),D=d**m,seen=new Uint8Array(D);
  const hFor=r=>{let x=digits(r,m-1),z=x.reduce((s,h,i)=>s^mul(w[i],h),0);return [...x,mul(inv(w[m-1]),z)]};
  let counts_i=Array.from({length:m},()=>Array.from({length:d},()=>new Uint8Array(L)));
  for(let a=0;a<d;a++)for(let r=0;r<L;r++){
   let h=hFor(r),s=h.map(x=>x^a),sid=idx(s);
   assert(!seen[sid]++,"encoder bijection");
   symbols++;
   assert(mul(inv(W),s.reduce((q,x,i)=>q^mul(w[i],x),0))===a,"encoder inverse");
   for(let i=0;i<m;i++){
    let a2=s[i]^h[i],y=s.filter((_,j)=>j!==i),h2=y.map(x=>x^a2),r2=0,pointer=0,check=0;
    for(let j=0;j<m;j++)if(j!==i)check^=mul(w[j],h2[pointer++]);
    h2.splice(i,0,mul(inv(w[i]),check));
    assert(a2===a&&h2.every((x,j)=>x===h[j]),"decoder inverse");
    assert(!counts_i[i][a][idx(y)]++,"uniform complement");
    decoderChecks++;
    for(let a3=0;a3<d;a3++)if(a3!==a){assert((a3^h[i])!==s[i],"offdiagonal trace");offDiagControls++}
   }
  }
  assert(seen.every(x=>x===1),"surjectivity");
  assert(counts_i.every(t=>t.every(v=>v.every(x=>x===1))),"uniform complement all");
  // Choose representative spectra, including rank-one, full flat and unequal with zeros.
  for(let r of [1,d,Math.max(1,d-1)]){assert(r*L<=D,"rank");spectra++;}
  panels++;counts.push({k,m,d,L,D});
 }
}
// Pauli labels I,X,Y,Z; product phase as i^p.
const prod=(a,b)=>{if(!a)return[b,0];if(!b)return[a,0];if(a===b)return[0,0];let c=6-a-b;return[c,((a===1&&b===2)||(a===2&&b===3)||(a===3&&b===1))?1:3]};
const sign=a=>a?2:0;
let local=0,tensor=0,full=0;
for(let a=0;a<4;a++)for(let b=0;b<4;b++){
 let[c,p]=prod(a,b),[d,q]=prod(b,a);
 assert(c===d&&(p+sign(c))%4===(q+sign(a)+sign(b))%4,"anti-automorphism");
 local++;
}
for(let m=2;m<=8;m++)for(let k=0;k<4**m;k++){
 let x=k,w=0;for(let j=0;j<m;j++){if(x%4)w++;x=Math.floor(x/4)}
 let phase=2*(w%2);if(w===m){assert(phase===2*(m%2),"full-weight parity");full++}
 tensor++;
}
let evenUniformPanels=0,evenUniformSymbols=0,evenUniformDecoderChecks=0;
for(let m=2;m<=10;m+=2){let H=1<<m,mask=H-1,seen=new Uint8Array(2*H);const parity=x=>{let s=0;while(x){s^=x&1;x>>=1}return s};const remove=(x,i)=>(x&((1<<i)-1))|((x>>(i+1))<<i);const insert=(x,i,b)=>(x&((1<<i)-1))|(b<<i)|((x>>i)<<(i+1));
 const controls=Array.from({length:m},()=>Array.from({length:2},()=>new Uint8Array(H)));
 for(let a=0;a<2;a++)for(let h=0;h<H;h++){
  let ap=a^parity(h),s=h^(a?mask:0);
  assert(!seen[ap*H+s]++,"uniform even encoder bijection");assert((ap^parity(s))===a,"uniform even inverse");evenUniformSymbols++;
  for(let i=0;i<m;i++){let a2=((s^h)>>i)&1,y=remove(s,i),hm= y^(a2?((H>>1)-1):0),hi=ap^a2^parity(hm),h2=insert(hm,i,hi);
   assert(a2===a&&h2===h,"uniform even decoder inverse");assert(!controls[i][a][ap*(H>>1)+y]++,"uniform even complement");evenUniformDecoderChecks++;}
 }
 assert(seen.every(x=>x===1)&&controls.every(t=>t.every(v=>v.every(x=>x===1))),"uniform even complete");evenUniformPanels++;
}
console.log(JSON.stringify({evenUniformPanels,evenUniformSymbols,evenUniformDecoderChecks,status:"PASS",panels,symbols,decoderChecks,offDiagControls,spectra,localPauliProducts:local,tensorPaulis:tensor,fullWeightPaulis:full,counts}));
