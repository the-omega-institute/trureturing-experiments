// Exact finite replay of the grouped-frame cyclicity construction.
// Integer orthogonal numerators, positive integer weights; modular nonzero
// determinant certifies nonzero over Q. No floating-point evidence.
const P=1000003n;
const mod=x=>((x%P)+P)%P;
const chk=(b,s)=>{if(!b)throw Error(s)};
for(let d=2n;d*d<=P;d++)chk(P%d!==0n,"prime modulus");
const inv=x=>{let r=1n,a=mod(x),e=P-2n;while(e){if(e&1n)r=mod(r*a);a=mod(a*a);e>>=1n;}return r};
let seed=123456789;
const rnd=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return 1n+BigInt(seed%23);};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
const house=n=>{
 const v=Array.from({length:n},rnd),d=dot(v,v);
 return [Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>(i===j?d:0n)-2n*v[i]*v[j])),d];
};
const mm=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0n)));
const frame=n=>{
 const [A,a]=house(n),[B,b]=house(n),M=mm(A,B),d=a*b;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)chk(dot(M[i],M[j])===(i===j?d*d:0n),"orthogonality");
 return [M,d];
};
const fullrank=A=>{
 A=A.map(r=>r.map(mod));let p=0;
 for(let j=0;j<A[0].length;j++){
  let k=A.findIndex((r,i)=>i>=p&&r[j]!==0n);if(k<0)continue;
  [A[p],A[k]]=[A[k],A[p]];let z=inv(A[p][j]);
  A[p]=A[p].map(x=>mod(x*z));
  for(let i=p+1;i<A.length;i++){let u=A[i][j];A[i]=A[i].map((x,t)=>mod(x-u*A[p][t]));}
  p++;
 }
 return p===A.length;
};
const mv=(A,x)=>A.map(r=>mod(dot(r,x)));
function make(k,parts){
 for(let trial=0;trial<100;trial++){
  const frames=parts.map(()=>frame(k));
  let vs=[];
  for(let g=0;g<parts.length;g++)for(let j=0;j<parts[g];j++){
   let [M,d]=frames[g],v=M.map(r=>r[j]);
   vs.push({g,v,d,w:rnd()});
  }
  if(vs.some(({d})=>mod(d)===0n))continue;
  let good=true;
  for(let i=0;i<vs.length;i++)for(let j=i+1;j<vs.length;j++){
   let a=vs[i],b=vs[j];
   if((dot(a.v,b.v)===0n)!==(a.g===b.g)){good=false;break;}
  }
  if(!good)continue;
  const S=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>
   mod(vs.reduce((s,{v,d,w})=>s+mod(w*v[i]*v[j]*inv(d*d)),0n))));
  for(let {v} of vs){
   let rows=[],x=v.map(mod);
   for(let j=0;j<k;j++){rows.push(x);x=mv(S,x);}
   if(!fullrank(rows)){good=false;break;}
  }
  if(good)return {count:vs.length,trial:trial+1};
 }throw Error("finite replay failed "+[k,...parts]);
}
let profiles=0,cyclic=0,trials=0;
for(let k=2;k<=7;k++){
 function rec(parts,len,lo){
  if(parts.length===len){
   if(parts.reduce((s,x)=>s+x,0)<k)return;
   const t=make(k,parts);profiles++;cyclic+=t.count;trials+=t.trial;return;
  }
  for(let p=lo;p<=k;p++)rec([...parts,p],len,p);
 }
 for(let len=2;len<=4;len++)rec([],len,1);
}
console.log(JSON.stringify({profiles,cyclicInputDeterminants:cyclic,trials}));
