// Exact finite replay for the one-exceptional-tick fixed-test cap theorem.
// Source model and original pausable COPY-count theorem: Research #484,
// Codex Research session 01a2705a. Requests #4371 formalizes that earlier result.
// This separate result concerns length caps of fixed words and a shared Hamming
// distance allowance. It is not an adaptive strategy or a Lean verification.
// Run from the repository root: node experiments/one-tick-reporter-fixed-caps/replay.js
// Expected output: {"caps":11377,"models":5130,"pairs":4753336,"knownPhase":1625872,"phasePairs":3127464,"cutoff":55}
// Literal mask enumeration tests sorted cap dominance; Mealy bisimulation
// refinement tests every inequivalent state pair without the row criterion.
// For each checked profile the k=1 trace suite repeats k times in the theorem.
// Exact independent finite replay, purely combinatorial.
function assert(c,m){if(!c)throw Error(m)}
function masks(n,T,c){let d=n+1,w='0'+'1'.repeat(n),A=new Set([0]);for(let len=0;len<=c;len++)for(let bits=0;bits<2**len;bits++){
 let s=len?bits.toString(2).padStart(len,'0'):'',m=s.startsWith('1'.repeat(n))?2**T:0;
 for(let j=0;j<T;j++)if(s.slice(j,j+d)===w)m|=1<<j;A.add(m)
}return [...A]}
function req(n,T,k){let d=n+1,L=[];for(let j=T-1;j>=Math.max(0,T-d);j--)for(let r=0;r<k;r++)L.push(d+j);if(T<d)for(let r=0;r<k;r++)L.push(n);return L}
function allCaps(max,b,cb,p=[]){cb(p);if(!b)return;for(let c=max;c>=1;c--)allCaps(c,b-1,cb,[...p,c])}
function capsAudit(){
 let panels=0; for(let n=1;n<=3;n++)for(let T=1;T<=4;T++)for(let k=1;k<=2;k++){
 let d=n+1,R=req(n,T,k),D=d+T-1,M=Array.from({length:D+1},(_,c)=>masks(n,T,c));
 let memo=new Map();
 function possible(C,remaining,i=0){
  if(remaining.every(x=>x===0))return true;
  if(i===C.length||remaining.some(x=>x>C.length-i))return false;
  let key=C.slice(i).join()+"/"+remaining.join();if(memo.has(key))return memo.get(key);
  let ans=M[C[i]].some(m=>possible(C,remaining.map((x,j)=>Math.max(0,x-((m>>j)&1))),i+1));
  memo.set(key,ans);return ans
 }
 // exhaustive nonincreasing cap sequences, restricted only by panel size.
 allCaps(D,Math.min(R.length+1,7),C=>{let pred=R.every((r,i)=>C[i]>=r);assert(possible(C,Array(T+1).fill(k))===pred,JSON.stringify({n,T,k,C,R}));panels++})
 }
 return panels
}
function words(a,n,cb,p=[]){if(!n){cb(p);return}for(let s=0;s<a;s++)words(a,n-1,cb,[...p,s])}
function primitive(A){return Array.from({length:A.length-1},(_,x)=>x+1).every(j=>A.some((v,i)=>v!==A[(i+j)%A.length]))}
function quotient(n,T,A,flip){
 let d=n+1,q=A.length,cut=d+T,B=i=>i===T-1?flip:A[i%q],w='0'+'1'.repeat(n);
 let states=[[0,'']],ids=new Map([['0:0:',0]]),edges=[]; // key includes length and suffix
 for(let i=0;i<states.length;i++){
  let [a,h]=states[i],row=[];
  for(let bit of ['0','1']){
   let z=h+bit,o=z===w?B(a+1-d):0,next=z.slice(-n),age=a+1;if(age>=cut+q)age=cut;
   let key=age+':'+next.length+':'+next;
   if(!ids.has(key)){ids.set(key,states.length);states.push([age,next])}row.push([o,ids.get(key)])
  }edges.push(row)
 }
 // Exact Mealy bisimulation refinement independently from row/crossing criterion.
 let c=Array(states.length).fill(0);
 while(true){let M=new Map(),r=edges.map(row=>{let key=row.map(([o,j])=>o+','+c[j]).join('|');if(!M.has(key))M.set(key,M.size);return M.get(key)});if(r.every((x,i)=>x===c[i]))break;c=r}
 return {states,edges,c}
}
function read(edges,s,w){let out=[];for(let b of w){let [o,j]=edges[s][Number(b)];s=j;out.push(o)}return out}
function suite(n,T,k){let d=n+1,w='0'+'1'.repeat(n),U=[];for(let a=0;a<Math.min(d,T);a++){let v='1'.repeat(a)+w.repeat(1+Math.floor((T-1-a)/d));for(let i=0;i<k;i++)U.push(v)}if(T<d)for(let i=0;i<k;i++)U.push('1'.repeat(n));return U}
function historyAudit(){
 let models=0,pairs=0,phasePairs=0,knownPhase=0,cutoff=0;for(let q=1;q<=4;q++)words(3,q,A=>{
 if(!primitive(A))return;
 for(let n=1;n<=3;n++)for(let T=1;T<=2*q+1;T++)for(let flip=0;flip<3;flip++){
 if(flip===A[(T-1)%q])continue;
 let {states,edges,c}=quotient(n,T,A,flip);let U=suite(n,T,1);let S=states.map((_,i)=>U.flatMap(w=>read(edges,i,w)));
 for(let i=0;i<S.length;i++)for(let j=0;j<i;j++){
   if(c[i]===c[j])continue;
   const same=states[i][0]%q===states[j][0]%q;
   if(!same&&T<2*q-1)continue;
   assert(S[i].some((x,t)=>x!==S[j][t]),JSON.stringify({n,T,A,flip,i,j}));pairs++;if(same)knownPhase++;else phasePairs++;
 }
 models++;
 }
 });
 for(let q=2;q<=12;q++)for(let n=1;n<=5;n++){let T=2*q-2,d=n+1,A=Array(q).fill(0);A[(T-1)%q]=1;let B=i=>i===T-1?0:A[i%q];let x=q-1,y=q-2;
 for(let j=0;j<T;j++)assert(B(x+j)===0&&B(y+j)===0,'cutoff');assert(B(x+T)!==B(y+T),'distinction');cutoff++}
 return {models,pairs,knownPhase,phasePairs,cutoff}
}
console.log(JSON.stringify({caps:capsAudit(),...historyAudit()}));
