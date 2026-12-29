const assert=require('node:assert/strict');
let anglePanels=0,arcPoints=0,neighborEdges=0,intermediateChecks=0;
for(let d=40;d<=140;d+=4)for(let k=1;k<d/12;k++){
 const half=d/2;
 for(let gplus=half-k;gplus<half;gplus++)for(let gminus=half-k;gminus<half;gminus++){
  const L=gplus,R=d-gminus;assert(R-L<=2*k);anglePanels++;
  const allowed=new Set([0,...Array.from({length:R-L+1},(_,i)=>L+i)]);
  for(let j=L;j<=R;j++){assert(Math.abs(j-half)<=k);arcPoints++;}
  for(let a=L;a<R;a++)for(let b=a+1;b<=R;b++){
   const gamma=b-a;assert(gamma<=2*k);neighborEdges++;
   for(let s=half-k;s<=half;s++)for(let r=half-k;r<=half;r++){
    const x=(a+d-s)%d,y=(b+d+r)%d;
    const dx=Math.min(x,d-x),dy=Math.min(y,d-y);
    assert(dx<=2*k&&dy<=2*k);if(allowed.has(x))assert(x===0);if(allowed.has(y))assert(y===0);
    if(allowed.has(x)&&allowed.has(y))assert(x===y);intermediateChecks++;
   }
  }
 }
}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b;}let d=gcd(a,b);return [a/d,b/d];}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0;},le=(a,b)=>assert(cmp(a,b)<=0),sum=a=>a.reduce(add,Q(0));
let panels=0,branchHigh=0,branchLow=0,priceHigh=0,priceLow=0;
for(let count=3;count<=26;count++)for(let seed=1;seed<=70;seed++){
 const n=Array.from({length:count},(_,i)=>Q(1+(seed*(i+2)*31+17*i*i)%151));
 const W=Array.from({length:count},(_,i)=>Q(1+(seed*(i+3)*13+i*i)%137,1+(seed+i*7)%43));
 const pi=n.map((x,i)=>mul(x,W[i]));
 const iN=n.reduce((j,x,i)=>cmp(x,n[j])>0?i:j,0),iP=pi.reduce((j,x,i)=>cmp(x,pi[j])>0?i:j,0);
 const Wmin=W.reduce((a,b)=>cmp(a,b)<=0?a:b),Wmax=W.reduce((a,b)=>cmp(a,b)>=0?a:b),R=div(Wmax,Wmin),N=sum(n),P=sum(pi);
 const bR=div(n[iN],mul(R,N)),pR=div(pi[iP],mul(R,P));panels++;
 for(let other=0;other<count;other++){
  for(const mode of ['n','p']){
   const j=mode==='n'?iN:iP;if(j===other||cmp(W[j],W[other])===0)continue;
   const a=cmp(W[j],W[other])>0?j:other,b=a===j?other:j;
   const S=Array.from({length:count},(_,i)=>i).filter(i=>i!==a&&i!==b&&((seed+i+other)%4!==0));if(!S.length)continue;
   const ns=sum(S.map(i=>n[i])),ps=sum(S.map(i=>pi[i]));
   if(mode==='n'&&a===j){le(bR,div(n[a],ns));branchHigh++;}
   if(mode==='n'&&b===j){le(bR,div(pi[b],ps));branchLow++;}
   if(mode==='p'&&a===j){le(pR,div(n[a],ns));priceHigh++;}
   if(mode==='p'&&b===j){le(pR,div(pi[b],ps));priceLow++;}
  }
 }
}
console.log(JSON.stringify({anglePanels,arcPoints,neighborEdges,intermediateChecks,panels,branchHigh,branchLow,priceHigh,priceLow}));
