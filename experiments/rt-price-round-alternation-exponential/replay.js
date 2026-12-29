const assert=require('node:assert/strict');
const perp=(s,t)=>(s+t)%2===1, plus=s=>(s+1)%4,minus=s=>(s+3)%4;
let words=0,intervals=0,forward=0,backward=0,cyclicChecks=0,lastChecks=0;
function verify(w,rev=false){
 const pos=[0,1,2,3].map(s=>w.flatMap((x,i)=>x===s?[i]:[]));
 const first=[0,1,2,3].sort((a,b)=>pos[a][0]-pos[b][0]);
 const sign=first.every((x,i)=>x===(first[0]+i)%4)?1:first.every((x,i)=>x===(first[0]+4-i)%4)?-1:0;
 if(sign){if(rev)lastChecks++;else if(sign===1)forward++;else backward++;}
 for(let S=0;S<4;S++)for(let j=1;j<pos[S].length;j++){
  const lo=pos[S][j-1],hi=pos[S][j],p=pos[plus(S)].filter(i=>lo<i&&i<hi),q=pos[minus(S)].filter(i=>lo<i&&i<hi);
  assert(p.length===1&&q.length===1);intervals++;
  if(sign){assert(sign===1?p[0]<q[0]:q[0]<p[0]);cyclicChecks++;}
 }
 for(let s=0;s<4;s++)for(let t=0;t<4;t++)if(perp(s,t))assert(Math.abs(pos[s].length-pos[t].length)<=1);
}
function dfs(w,counts,last){
 if(counts.every(c=>c>=2)){
  words++;verify(w);verify([...w].reverse(),true);
 }
 if(w.length===16)return;
 for(let s=0;s<4;s++){
  if(counts[s]>=5)continue;
  let ok=true;for(let t=0;t<4;t++)if(perp(s,t)&&last[Math.min(s,t)*4+Math.max(s,t)]===s)ok=false;
  if(!ok)continue;
  const L=[...last];for(let t=0;t<4;t++)if(perp(s,t))L[Math.min(s,t)*4+Math.max(s,t)]=s;
  counts[s]++;w.push(s);dfs(w,counts,L);w.pop();counts[s]--;
 }
}
dfs([],Array(4).fill(0),Array(16).fill(-1));
let wedgeChecks=0;
for(let n=32;n<=160;n+=8){let q=n/4,e=n/16;for(let gamma=1;gamma<=e;gamma++)for(let aDir=-q;aDir<=gamma-q;aDir++)for(let bDir=q-e;bDir<=q+e;bDir++){assert(bDir-aDir>q&&bDir-aDir<3*q);wedgeChecks++;}}
let rounds=0,stepChecks=0,endpointChecks=0;
for(let m=2;m<=70;m++)for(let start=0;start<2;start++)for(let delta=-1;delta<=1;delta++)for(const base of [2n,3n,5n]){
 const other=m+delta;if(other<1)continue;
 if(start===0&&!(other===m||other===m-1))continue;
 if(start===1&&!(other===m||other===m+1))continue;
 let seq=[],count=[0,0],curr=start;while(count[0]<m||count[1]<other){assert(count[curr]<(curr===0?m:other));seq.push(curr);count[curr]++;curr=1-curr;}
 const S=seq.flatMap((x,i)=>x===0?[i]:[]),T=seq.flatMap((x,i)=>x===1?[i]:[]),L=seq.length;
 const n=Array.from({length:L},(_,i)=>base**BigInt(L-i)),pi=Array.from({length:L},(_,i)=>base**BigInt(i));
 for(let k=1;k<S.length;k++){
  let lo=S[k-1],hi=S[k],mid=T.filter(i=>lo<i&&i<hi);assert(mid.length===1);assert(n[hi]*base<=n[mid[0]]);assert(pi[lo]*base<=pi[mid[0]]);
 }
 for(let k=1;k<=m-3;k++){
  const lo=S[k],hi=S[k+1],mid=T.filter(i=>lo<i&&i<hi)[0],j=T.indexOf(mid);
  assert(j>0&&j<T.length-1&&T[j-1]<lo&&hi<T[j+1]);
  assert(n[hi]*base**2n<=n[lo]);assert(pi[lo]*base**2n<=pi[hi]);
  assert(pi[lo]*n[hi]*base**4n<=pi[hi]*n[lo]);stepChecks++;
 }
 if(m>=4){
  const p=S[1],q=S[m-2],e=BigInt(m-3);
  assert(n[q]*base**(2n*e)<=n[p]);assert(pi[p]*base**(2n*e)<=pi[q]);
  assert(pi[p]*n[q]*base**(4n*e)<=pi[q]*n[p]);endpointChecks++;
 }
 rounds++;
}
console.log(JSON.stringify({words,intervals,forward,backward,cyclicChecks,lastChecks,wedgeChecks,rounds,stepChecks,endpointChecks}));
