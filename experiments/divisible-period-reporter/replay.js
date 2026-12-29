// Exact independent literal scheduling audit for q|d, no adaptive tests.
const assert=x=>{if(!x)throw Error("assert")};
function multisets(q,b,cb,a=[],i=0){if(!b)return cb(a);for(let j=i;j<q;j++)multisets(q,b-1,cb,[...a,j],j)}
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r};
function cost(q,d,S,k){
 const B=S.length,M=(1<<B)-1;
 const calc=prefix=>{
  let E=Array.from({length:M+1},()=>Array(B).fill(Infinity));
  // Earliest legal next occurrence, obtained by literally incrementing start.
  const fit=(at,s)=>{while(at%q!==s)at++;return at+d};
  for(let j=0;j<B;j++)E[1<<j][j]=fit(prefix,S[j]);
  const V=Array(M+1).fill(Infinity);V[0]=0;
  for(let mask=1;mask<=M;mask++)for(let j=0;j<B;j++)if(mask>>j&1){
   V[mask]=Math.min(V[mask],E[mask][j]-prefix-d*pop(mask));
   for(let l=0;l<B;l++)if(!(mask>>l&1))E[mask|1<<l][l]=Math.min(E[mask|1<<l][l],fit(E[mask][j],S[l]));
  }return V;
 };
 const P=calc(d-1),O=calc(0);
 let prev=Array(M+1).fill(Infinity);prev[0]=0;
 for(let r=0;r<k;r++){let V=Array(M+1).fill(Infinity);for(let m=0;m<=M;m++)for(let s=m;;s=(s-1)&m){V[m]=Math.min(V[m],prev[m^s]+P[s]);if(!s)break}prev=V}
 const exact=prev[M];let extra=prev.slice();
 for(let m=1;m<=M;m++)for(let s=m;s;s=(s-1)&m)extra[m]=Math.min(extra[m],extra[m^s]+O[s]);
 return [exact,extra[M]];
}
function span(q,S){let W=q-1;for(const s of S)W=Math.min(W,Math.max(...S.map(t=>(t-s+q)%q)));return W}
function primitive(A){return [...Array(A.length-1)].every((_,j)=>A.some((x,i)=>x!==A[(i+j+1)%A.length]))}
function splitter(A,S,k){let q=A.length;for(let r=0;r<q;r++)for(let s=r+1;s<q;s++)if(S.filter(i=>A[(r+i)%q]!==A[(s+i)%q]).length<k)return false;return true}
function word(d,starts,prefix){let a=Array(prefix).fill(1);for(let t of starts){while(a.length<t)a.push(1);a.push(0);for(let i=1;i<d;i++)a.push(1)}return a}
function construct(q,d,S,k,extra){let off=S.find(s=>Math.max(...S.map(t=>(t-s+q)%q))===span(q,S));let U=S.map(t=>(t-off+q)%q).sort((a,b)=>a-b);
 let pref=[],normal=[];let next=d-1,other=0;
 for(let u of U){let r=(q-1+u)%q;if(extra&&u>0){while(other%q!==r)other++;normal.push(other);other+=d}else{while(next%q!==r)next++;pref.push(next);next+=d}}
 return [word(d,pref,d-1),...Array.from({length:k-1},()=>word(d,[],d-1)),...(normal.length?[word(d,normal,0)]:[])];
}
function trace(A,d,h,w){let a=h.slice(),res=[];for(let x of w){a.push(x);let tail=a.slice(-d);res.push(tail.length===d&&tail[0]===0&&tail.slice(1).every(x=>x===1)?A[a.length%A.length]:0)}return res}
function signatures(A,d,h,tests){return tests.flatMap(w=>trace(A,d,h,w))}
function residuals(A,d){let q=A.length,states=[];for(let phase=0;phase<q;phase++){let n=d+phase;while(n%q!==phase)n++;for(let bits=0;bits<1<<(d-1);bits++){let h=Array(n).fill(1);for(let j=0;j<d-1;j++)h[n-d+1+j]=(bits>>j)&1;states.push(h)}}return states}
function longTests(q,d){let words=[word(d,[],d-1)];for(let i=0;i<q;i++)words.push(word(d,[i],0));return words}
function run(){
 let placement=0,tablePanels=0,historyPairs=0;
 for(let q=2;q<=6;q++)for(let b=1;b<=5;b++)multisets(q,b,S=>{let W=span(q,S);for(let d of [q,2*q])for(let k=1;k<=3;k++){let C=Array.from({length:q},(_,r)=>cost(q,d,S.map(s=>(s+r)%q),k));let c=[Math.min(...C.map(x=>x[0])),Math.min(...C.map(x=>x[1]))];assert(c[0]===W&&c[1]===Math.max(0,W-1));placement++}});
 for(let q=2;q<=5;q++)for(let bits=0;bits<1<<q;bits++){let A=Array.from({length:q},(_,i)=>(bits>>i)&1);if(!primitive(A))continue;let d=q;for(let k=1;k<=3;k++){
 let best=null,W=Infinity;for(let b=k;b<=q*k&&!best;b++)multisets(q,b,S=>{if(splitter(A,S,k)&&span(q,S)<W){best=S;W=span(q,S)}});assert(best);
 const rs=residuals(A,d), sig=rs.map(h=>signatures(A,d,h,longTests(q,d)));
 for(let extra of [false,true]){let tests=construct(q,d,best,k,extra);assert(tests.reduce((s,w)=>s+w.length,0)===k*(d-1)+d*best.length+Math.max(0,W-(extra?1:0)));
 let out=rs.map(h=>signatures(A,d,h,tests));for(let i=0;i<rs.length;i++)for(let j=i+1;j<rs.length;j++)if(sig[i].join()!==sig[j].join()){
  assert(out[i].filter((x,t)=>x!==out[j][t]).length>=k);historyPairs++;
 }}
 tablePanels++;
 }}
 return {placement,tablePanels,historyPairs};
}
console.log(JSON.stringify(run()));
