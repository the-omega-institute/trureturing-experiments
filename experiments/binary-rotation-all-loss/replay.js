"use strict";
// Three separate exact checks: root literal mask/DP, independent literal/path two-loss,
// and independent full DP/union-find/literal controls. Run using Node.js.
console.log("root literal mask and DP");
(()=>{
// Root independent exact binary all-loss dynamic program vs literal cyclic run oracle.
// No floating-point tolerance. All bitsets for subset sums use BigInt.
const gcd=(a,b)=>b?gcd(b,a%b):a;
function dpMax(q){
 const best=Array(q).fill(Infinity);
 for(let a=1;a<q;a++) if(gcd(a,q-a)===1) best[a]=2;
 if(q===4)best[2]=3;
 if(q===6)best[3]=4;
 let panels=0;
 for(let L=2;L<=Math.floor(q/2);L++) for(let s=1;s<=Math.floor(q/2);s++){
   const g=gcd(q,s); if(g>=L)continue;panels++;
   const by=Array.from({length:g},()=>[]);
   for(let i=0;i<L;i++){
     let k=1,j=(i+s)%q;while(j>=L){j=(j+s)%q;k++;}
     by[i%g].push(k);
   }
   let U=1n,M=0n;
   for(const lengths of by){
     let E=1n,tot=lengths.reduce((a,b)=>a+b,0);
     for(const k of lengths)E|=E<<BigInt(k);
     const endpoints=1n|(1n<<BigInt(tot)),interior=E&~endpoints;
     let newU=0n,newM=0n;
     for(let a=0;a<=tot;a++){
       const sh=BigInt(a);
       if((E>>sh)&1n)newM|=M<<sh;
       if((interior>>sh)&1n)newM|=U<<sh;
       if((endpoints>>sh)&1n)newU|=U<<sh;
     }
     U=newU;M=newM;
   }
   for(let a=1;a<q;a++)if((M>>BigInt(a))&1n)best[a]=Math.min(best[a],L);
 }
 return {best,panels};
}
function literal(q){
 const best=Array(q).fill(-1),all=(1<<q)-1;
 let masks=0;
 for(let w=1;w<all;w++){
   let a=0;for(let x=w;x;x&=x-1)a++;
   if(a>q/2||gcd(a,q-a)===1)continue;
   let C=0,primitive=true;
   for(let s=1;s<=q/2;s++){
      const d=w^(((w<<s)|(w>>(q-s)))&all);
      if(!d){primitive=false;break;}
      let r=0;for(let j=0;j<2*q;j++){if((d>>(j%q))&1)r=0;else {r++;C=Math.max(C,r);}}
   }
   masks++;if(primitive)best[a]=Math.max(best[a],C);
 }
 return {best,masks};
}
function twoLoss(a,b){
 const g=gcd(a,b);if(g<=2)return false;
 if(a===b||g===3)return true;
 if(g!==4)return false;
 const h=a/4,j=b/4;return (h%2===1&&h<2*j)||(j%2===1&&j<2*h);
}
let tested=0,masks=0,panels=0;
for(let q=3;q<=20;q++){
 const d=dpMax(q),l=literal(q);panels+=d.panels;masks+=l.masks;
 for(let a=1;a<=q/2;a++){
   if(gcd(a,q-a)<=1)continue;
   if(q-l.best[a]!==d.best[a])throw Error("literal mismatch "+[q,a,q-l.best[a],d.best[a]]);
   if(gcd(a,q-a)>2&&(d.best[a]===4)!==twoLoss(a,q-a))throw Error("two loss mismatch "+[q,a]);
   tested++;
 }
}
console.log(JSON.stringify({tested,masks,panels}));

})();
console.log("independent two-loss path and literal");
(()=>{
function gcd(a,b){return b?gcd(b,a%b):a}
function pred(a,b){const g=gcd(a,b),h=a/g,j=b/g;return a===b||g===3||g===4&&((h%2===1&&h<2*j)||(j%2===1&&j<2*h))}
function primitiveGap(w){const q=w.length;let best=0;for(let s=1;s<=q>>1;s++){let run=0,mix=false;for(let i=0;i<2*q;i++){if(w[i%q]===w[(i+s)%q]){if(++run>=q)return -1;best=Math.max(best,run)}else{mix=true;run=0}}if(!mix)return -1}return best}
let literal=0,eligibleLiteral=0,contentLiteral=0;
for(let q=6;q<=18;q++){let best=Array(q+1).fill(-1);
for(let mask=1;mask<(1<<q)-1;mask++){literal++;let w=Array.from({length:q},(_,i)=>mask>>i&1),a=w.reduce((x,y)=>x+y),b=q-a;if(gcd(a,b)<=2)continue;eligibleLiteral++;let c=primitiveGap(w);best[a]=Math.max(best[a],c)}
for(let a=1;a<q;a++){let b=q-a;if(gcd(a,b)<=2)continue;contentLiteral++;if(best[a]<0||best[a]>q-4||(best[a]===q-4)!==pred(a,b))throw Error(JSON.stringify({q,a,b,c:best[a]}))}}
let shifts=0,words=0,eligiblePaths=0,contentPaths=0;
for(let q=6;q<=180;q++){let got=new Set;
for(let s=1;s<=q>>1;s++){if(gcd(q,s)>=4)continue;shifts++;
let p=Array.from({length:q},(_,i)=>i);function find(i){while(p[i]!==i)i=p[i];return i};for(let i=4;i<q;i++)p[find(i)]=find((i+s)%q);
let roots=[...new Set(p.map((_,i)=>find(i)))];if(roots.length!==4)throw Error('components');
let idx=p.map((_,i)=>roots.indexOf(find(i)));for(let h=1;h<8;h++){words++;let w=idx.map(i=>h>>i&1),a=w.reduce((a,b)=>a+b),b=q-a;if(gcd(a,b)<=2)continue;eligiblePaths++;let mix=w.some((x,i)=>x!==w[(i+s)%q]);let c=primitiveGap(w);if(c>=0){if(!mix||c!==q-4)throw Error('agreement');got.add(a);got.add(b)}else if(mix&&q>=8)throw Error('period bound')}}
for(let a=1;a<q;a++){let b=q-a;if(gcd(a,b)<=2)continue;contentPaths++;if(got.has(a)!==pred(a,b))throw Error(JSON.stringify({q,a,b,got:got.has(a)}))}}
console.log(JSON.stringify({literal,eligibleLiteral,contentLiteral,shifts,words,eligiblePaths,contentPaths}));
})();
console.log("independent full DP, union-find and literal");
(()=>{
function gd(a,b){while(b){[a,b]=[b,a%b]}return a}
function literalGap(w){let q=w.length,best=0;for(let s=1;s<=q>>1;s++){let t=0;for(let i=0;i<2*q;i++){if(w[i%q]===w[(i+s)%q]){if(++t===q)return -1;best=Math.max(best,t)}else t=0}}return best}
function lengths(q,L,s){let g=gd(q,s),P=Array.from({length:g},()=>[]),seen=new Uint8Array(q);for(let i=0;i<L;i++){let j=(i+s)%q,n=1;while(j>=L){if(seen[j])throw Error("duplicate");seen[j]=1;j=(j+s)%q;n++}P[i%g].push(n)}if(P.some(a=>a.reduce((x,y)=>x+y,0)!==q/g))throw Error("orbit length");return P}
function dp(q,P){let U=1n,M=0n;for(let a of P){let bits=1n,n=a.reduce((x,y)=>x+y,0);for(let k of a)bits|=bits<<BigInt(k);let Mnext=0n;for(let i=0;i<=n;i++)if((bits>>BigInt(i))&1n){Mnext|=M<<BigInt(i);if(i!==0&&i!==n)Mnext|=U<<BigInt(i)}U|=U<<BigInt(n);M=Mnext}return M}
function brutePanel(q,L,s){let p=Array.from({length:q},(_,i)=>i);function root(i){while(p[i]!==i)i=p[i];return i}for(let i=L;i<q;i++)p[root(i)]=root((i+s)%q);let r=[...new Set(p.map((_,i)=>root(i)))];if(r.length!==L)throw Error("component count");let ix=p.map((_,i)=>r.indexOf(root(i))),out=0n;for(let mask=1;mask<1<<L;mask++){let w=ix.map(i=>mask>>i&1);if(w.some((x,i)=>x!==w[(i+s)%q])){if(literalGap(w)<q-L)throw Error("primitive lemma");out|=1n<<BigInt(w.reduce((a,b)=>a+b))}}return out}
let panels=0,assignments=0,literalWords=0,literalPrimitive=0,contents=0,largePanels=0,largeContents=0;
for(let q=2;q<=18;q++){let b=Array(q+1).fill(-1);for(let m=1;m<(1<<q)-1;m++){literalWords++;let w=Array.from({length:q},(_,i)=>m>>i&1),a=w.reduce((x,y)=>x+y),c=literalGap(w);if(c>=0){literalPrimitive++;b[a]=Math.max(b[a],c)}}let d=Array(q+1).fill(-1);for(let L=2;L<=q>>1;L++){let all=0n;for(let s=1;s<=q>>1;s++){if(gd(q,s)>=L)continue;panels++;assignments+=(1<<L)-1;let v=dp(q,lengths(q,L,s));if(v!==brutePanel(q,L,s))throw Error("panel mismatch");all|=v}for(let a=1;a<q;a++)if(d[a]<0&&((all>>BigInt(a))&1n))d[a]=q-L}
for(let a=1;a<q;a++){contents++;let e=d[a];if(q<8){if(gd(a,q-a)===1)e=q-2;else if(gd(a,q-a)===2)e=q-3;else e=q-4}if(e!==b[a])throw Error(JSON.stringify({q,a,e,b:b[a]}))}}
for(let q=8;q<=100;q++){let ans=Array(q+1).fill(-1);for(let L=2;L<=q>>1;L++){let all=0n;for(let s=1;s<=q>>1;s++)if(gd(q,s)<L){largePanels++;all|=dp(q,lengths(q,L,s))}for(let a=1;a<q;a++)if(ans[a]<0&&((all>>BigInt(a))&1n))ans[a]=q-L;if(ans.slice(1,-1).every(x=>x>=0))break}for(let a=1;a<q;a++){largeContents++;let b=q-a,g=gd(a,b),h=a/g,j=b/g;let p=a===b||g===3||g===4&&(h%2&&h<2*j||j%2&&j<2*h);if(ans[a]<q-(q>>1)||g===1&&ans[a]!==q-2||g===2&&ans[a]!==q-3||g>2&&((ans[a]===q-4)!==!!p||ans[a]>q-4))throw Error("large classification")}}console.log(JSON.stringify({panels,assignments,literalWords,literalPrimitive,contents,largePanels,largeContents}));
})();
