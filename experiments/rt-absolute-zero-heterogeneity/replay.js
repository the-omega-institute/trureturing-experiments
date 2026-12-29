const assert=require('node:assert/strict');
function axisWords(len){let out=[];function dfs(a,top){if(a.length===len){out.push([a.slice(),top]);return;}for(let x=0;x<=top+1;x++){a.push(x);dfs(a,Math.max(top,x));a.pop();}}dfs([0],0);return out;}
const lists=new Map(Array.from({length:6},(_,i)=>[i+1,axisWords(i+1)]));
let words=0,listPairs=0,forbidden=0,afterCycle=0,betweenCycle=0,before=0;
function verify(w,counts){
 const pos=[0,1,2].map(s=>w.flatMap((v,i)=>v===s?[i]:[]));const S=pos[2];
 const firstTargets=[0,1].map(t=>pos[t].map((p,i)=>[p,i]).filter(([p])=>S[0]<p&&p<S[1]));
 assert(firstTargets.every(x=>x.length===1));const ranks=firstTargets.map(x=>x[0][1]);
 words++;
 for(const [A,maxA] of lists.get(counts[0]))for(const [B,maxB] of lists.get(counts[1])){
  if(maxA!==maxB)continue;listPairs++;const L=[A,B],ax=ranks.map((r,t)=>L[t][r]);
  if(S[0]<pos[0][0]&&S[0]<pos[1][0]){
   assert.deepEqual(ranks,[0,0]);assert(ax[0]===0&&ax[1]===0);before++;continue;
  }
  if(ax[0]===ax[1]){forbidden++;continue;}
  let E,F,k,idx;
  if(S[0]>pos[0][0]&&S[0]>pos[1][0]){
   assert.deepEqual(ranks,[1,1]);assert(ax.includes(0)&&ax.includes(1));
   E=ax[0]===1?0:1;F=1-E;k=L[F].indexOf(1);assert(k>=2);
   idx=k-1;assert(idx>=1);
   afterCycle++;
  }else{
   E=pos[0][0]<S[0]?0:1;F=1-E;
   assert(ranks[E]===1&&ranks[F]===0);assert(ax[E]===1&&ax[F]===0);
   k=L[F].indexOf(1);assert(k>=1);idx=k;assert(idx>=1);betweenCycle++;
  }
  assert(L[E][1]===1&&L[F][k]===1&&L[F].indexOf(1)===k);
  assert(idx<S.length&&k<pos[F].length);
  const candidates=S.map((p,i)=>[p,i]).filter(([p])=>pos[F][k-1]<p&&p<pos[F][k]);
  assert(candidates.length===1&&candidates[0][1]===idx);
 }
}
function dfs(w,c,last){
 if(c[0]>0&&c[1]>0&&c[2]>=2)verify(w,c);
 if(w.length>=16)return;
 for(let s=0;s<3;s++){
  if(c[s]>=6)continue;
  let L=last.slice(),ok=true;
  if(s===2){for(let t=0;t<2;t++){if(last[t]===2)ok=false;L[t]=2;}}
  else{if(last[s]===s)ok=false;L[s]=s;}
  if(!ok)continue;c[s]++;w.push(s);dfs(w,c,L);w.pop();c[s]--;
 }
}
dfs([],Array(3).fill(0),Array(2).fill(-1));
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return [a/g,b/g];}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0;},sum=a=>a.reduce(add,Q(0)),eq=(a,b)=>assert.deepEqual(a,b),le=(a,b)=>assert(cmp(a,b)<=0),one=Q(1);
let constants=0,geometric=0,sideBalance=0,zeroRoute=0;
for(let d=32;d<=128;d++)for(let num=1;num<=10;num++){
 const kap=Q(1,d),rho=Q(10+num,10),K=div(rho,sub(one,sq(kap)));
 assert(cmp(K,Q(3))<0);assert(cmp(mul(sq(kap),K),one)<0);
 assert(cmp(div(one,sq(kap)),sq(K))>0);
 const c=div(one,mul(Q(2),add(one,rho)));
 assert(cmp(div(sub(c,kap),rho),kap)>0);constants+=4;
 for(let len=2;len<=20;len++){
  let seq=[];for(let j=0;j<len;j++)seq.push(Q(1,BigInt(d)**BigInt(2*j)));
  for(let lead=0;lead<len;lead++){
   let tot=sum(seq.slice(lead).filter((_,i)=>(i+num)%3!==2||i===0));
   le(seq[lead],tot);le(tot,div(seq[lead],sub(one,sq(kap))));geometric+=2;
  }
 }
 // Per-axis mass side balance controls with actual integer branch sizes
 // and positive zero-price normalization factors. Magnitude ratio reciprocal
 // relation is exact in the ratio, no square-root rounding.
 const ratio=Q(num+2,num+3),np=ratio[0]*BigInt(d),nm=ratio[1]*BigInt(d);
 const t=Q(d-1,d),k=Q(3),no=Q(7),po=Q(11),Wo=div(po,no);
 const nplus=Q(np),nminus=Q(nm),pip=mul(nplus,add(Wo,one)),pim=mul(nminus,add(Wo,Q(2)));
 assert(cmp(div(pip,nplus),Wo)>0&&cmp(div(pim,nminus),Wo)>0);
 eq(nplus,mul(ratio,nminus));sideBalance++;
 for(const ni of [nplus,nminus])eq(div(mul(k,mul(ni,po)),t),mul(div(mul(k,no),t),mul(ni,Wo))),zeroRoute++;
 const pl=Q(num+2,d),pm=div(pl,ratio),nL=Q(100);
 assert(cmp(div(pl,nL),Wo)<0&&cmp(div(pm,nL),Wo)<0);
 eq(pl,mul(ratio,pm));sideBalance++;
 for(const pi of [pl,pm])eq(div(mul(k,mul(no,pi)),t),mul(div(mul(k,no),t),pi)),zeroRoute++;
}
console.log(JSON.stringify({words,listPairs,before,forbidden,afterCycle,betweenCycle,constants,geometric,sideBalance,zeroRoute}));
