// Exact finite anchored contrast / facet marginal checks. No dependencies.
'use strict';
let seed=20261228n; const rng=m=>{seed=(seed*1664525n+1013904223n)%4294967296n;return Number(seed%BigInt(m));};
const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
function cube(dims){let X=[[]];for(const n of dims) X=X.flatMap(a=>Array.from({length:n},(_,i)=>[...a,i]));return X}
const r=(o,a,y)=>a===o||a===y?1n:0n;
const b=(o,a,x)=>(x===a?1n:0n)-(a!==o&&x===o?1n:0n);
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n);
const matvec=(M,t)=>M.map(x=>dot(x,t));
let profiles=0,tensorRows=0,faceRows=0,menuRows=0,kernelRows=0,consistencyRows=0;
for(const dims of [[],[1],[2],[3],[1,2],[2,2],[2,3],[1,3,2],[2,2,2],[2,3,2],[2,2,2,2],[3,2,3,1],[2,3,2,2]]){
 let X=cube(dims),N=X.length,D=dims.length,facemax=1<<D;
 for(let iter=0;iter<12;iter++){
  let o=dims.map(rng),support=a=>a.reduce((m,x,i)=>m|(x!==o[i]?1<<i:0),0);
  let supp=X.map(support), key=new Map(X.map((x,i)=>[x.join(','),i]));
  let read=X.map(a=>X.map(y=>a.reduce((p,v,i)=>p*r(o[i],v,y[i]),1n)));
  let basis=X.map(x=>X.map(a=>a.reduce((p,v,i)=>p*b(o[i],v,x[i]),1n)));
  let t=X.map(()=>BigInt(rng(31)-15)),c=matvec(read,t);
  if(!eq(matvec(basis,c),t)||!eq(matvec(read,matvec(basis,t)),t))throw Error('inverse');tensorRows+=2*N;
  const marginal=(S,u)=>{let v=Array(N).fill(0n);X.forEach((x,i)=>{let y=x.map((z,j)=>(S&(1<<j))?z:o[j]);v[key.get(y.join(','))]+=u[i]});return v;};
  for(let a=0;a<N;a++){if(marginal(supp[a],t)[a]!==c[a])throw Error('coefficient');tensorRows++;}
  for(let S=0;S<facemax;S++){
    let truncated=c.map((x,a)=>(supp[a]&S)===supp[a]?x:0n),actual=marginal(S,t);
    if(!eq(matvec(read,actual),truncated)||!eq(matvec(basis,truncated),actual))throw Error('face');
    faceRows+=2*N;
    for(let T=0;T<facemax;T++){if(!eq(marginal(T,actual),marginal(S&T,t)))throw Error('composition');faceRows+=N;}
  }
  let menu=Array.from({length:facemax},(_,i)=>i).filter(()=>rng(3)===0);
  let visible=supp.map(a=>menu.some(S=>(a&S)===a));
  let d=X.map(()=>BigInt(rng(19)-9)),delta=d.map((x,i)=>visible[i]?0n:x),ker=matvec(basis,delta),u=t.map((x,i)=>x+ker[i]);
  if(!eq(matvec(read,ker),delta))throw Error('kernel coordinates');kernelRows+=N;
  for(const S of menu){if(!eq(marginal(S,u),marginal(S,t))||!eq(marginal(S,ker),Array(N).fill(0n)))throw Error('kernel');menuRows+=N;kernelRows+=N;}
  if(!eq(matvec(read,u).map((v,i)=>visible[i]?v:0n),c.map((v,i)=>visible[i]?v:0n)))throw Error('visible');menuRows+=N;
  let g=new Map(menu.map(S=>[S,marginal(S,t)]));
  for(const S of menu){
    if(!eq(marginal(S,g.get(S)),g.get(S)))throw Error('anchored');consistencyRows+=N;
    for(const T of menu){if(!eq(marginal(S&T,g.get(S)),marginal(S&T,g.get(T))))throw Error('intersection');consistencyRows+=N;}
  }
  let liftC=X.map((_,a)=>{let S=menu.find(S=>(supp[a]&S)===supp[a]);return S===undefined?0n:matvec(read,g.get(S))[a]});
  let lift=matvec(basis,liftC);
  for(const S of menu){if(!eq(marginal(S,lift),g.get(S)))throw Error('consistency lift');consistencyRows+=N;}
  profiles++;
 }
}
console.log(JSON.stringify({profiles,tensorRows,faceRows,menuRows,kernelRows,consistencyRows}));