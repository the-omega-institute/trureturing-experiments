// Independent inverse traversal: enumerate landing slots by required displacement, with
// occurrence counters and direct intervening-label constraint, not author's stack or Set.
const assert=(x,m)=>{if(!x)throw Error(m)};
const rows=[]; let total=0, natural=0, chords=0;
for(let m=2;m<=16;m++){
 const n=3*m,len=6*m,desc=(a,b)=>Array.from({length:a-b+1},(_,i)=>a-i).flatMap(x=>[x,x]);
 const L=desc(m,1),H=desc(3*m,2*m+1),M=desc(2*m,m+1);
 const A=H.concat(L,M),B=L.concat(H,M),Z=desc(m+1,2).concat(desc(3*m,2*m+2),[1,2*m+1]);
 const E=Array.from({length:m},(_,i)=>[0,2*i+1]).flat(),D=E.concat(E,Array.from({length:m},(_,i)=>[2*m+1+3*i,2*m+2+3*i]).flat());
 const equal=(x,y)=>String(x)===String(y);
 const count=new Uint8Array(n+1),w=[],occ=new Uint8Array(len+1),prefix=[],complete=[];
 let calls=0;
 function rec(t){
  calls++; if(t===4*m)prefix.push(w.slice());if(t===len){complete.push(w.slice());return}
  const d=D[t];let maxOpen=0;for(let p=1;p<=n;p++)if(count[p]===1)maxOpen=p;
  // actual least-vacant interval: landed s vacant, previous d consecutive occupied
  for(let s=1+d;s<=n+d&&s<=len;s++){
   const p=s-d;if(occ[s]||count[p]===2||(count[p]===1?p!==maxOpen:p<=maxOpen))continue;
   let ok=true;for(let h=p;h<s;h++)if(!occ[h]){ok=false;break}if(!ok)continue;
   occ[s]=1;count[p]++;w.push(p);rec(t+1);w.pop();count[p]--;occ[s]=0;
  }
 }
 rec(0);assert(prefix.length===3&&[A.slice(0,4*m),B.slice(0,4*m),Z].every(x=>prefix.some(y=>equal(x,y))),"prefix "+m);
 assert(complete.length===2&&complete.some(w=>equal(w,A))&&complete.some(w=>equal(w,B)),"fibre "+m);total+=calls;
 function statePath(word){
  let seen=Array(n+1).fill(0),park=0n,states=[JSON.stringify([seen,park.toString()])];
  for(const p of word){let s=p;while(park>>BigInt(s)&1n)s++;park|=1n<<BigInt(s);seen[p]++;states.push(JSON.stringify([seen,park.toString()]));}
  return states;
 }
 function step(st,p,d){
  let [cnt,o]=JSON.parse(st),park=BigInt(o);let max=0;for(let l=1;l<=n;l++)if(cnt[l]===1)max=l;
  if(cnt[p]===2||(cnt[p]===1?p!==max:p<=max))return null;
  let s=p;while(park>>BigInt(s)&1n)s++;if(s-p!==d)return null;cnt[p]++;return JSON.stringify([cnt,(park|1n<<BigInt(s)).toString()]);
 }
 const sa=statePath(A),sb=statePath(B);
 for(let t=0;t<=len;t++)assert((sa[t]===sb[t])===(t===0||t>=4*m),"state");
 let edges=0;
 for(let t=0;t<4*m;t++)for(const st of new Set([sa[t],sb[t]]))for(let p=1;p<=n;p++){chords++;let next=step(st,p,D[t]);if(next!==null&&(next===sa[t+1]||next===sb[t+1]))edges++;}
 assert(edges===8*m,"chord count");
 // Independently enumerate all possible raw moves on the pair-label order.
 for(const [u,v] of [[A,B],[B,A]]){
  let a=u.filter((_,i)=>i%2===0),b=v.filter((_,i)=>i%2===0);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){let q=a.slice();[q[i],q[j]]=[q[j],q[i]];natural++;assert(!equal(q,b),"exchange/transposition");}
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){let q=a.slice(),x=q.splice(i,1)[0];q.splice(j,0,x);natural++;assert(!equal(q,b),"relocation");}
  // odd reinsertion gap cannot create all-adjacent pairs when distinct labels.
 }
 assert(A.slice(0,4*m).every((a,i)=>a!==B[i])&&equal(A.slice(4*m),B.slice(4*m)),"span");
 rows.push({m,calls,edges,degree:edges/2});
}
console.log(JSON.stringify({rows,total,natural,chords,status:"PASS"}));
