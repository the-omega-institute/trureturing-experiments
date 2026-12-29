// Exact independent bounded-observer boundary and fibre replay.
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const ints=n=>Array.from({length:n},(_,i)=>i);
function counts(ds,C){
 const T=ds.reduce((x,d,i)=>x+d*C[i],0);let f=Array(T+1).fill(0n);f[0]=1n;
 for(let i=0;i<ds.length;i++){let g=Array(T+1).fill(0n);for(let t=0;t<=T;t++)if(f[t])for(let z=0;z<=C[i]&&t+z*ds[i]<=T;z++)g[t+z*ds[i]]+=f[t];f=g}
 return f
}
function unlimited(ds,T){let f=Array(T+1).fill(0n);f[0]=1n;for(const d of ds)for(let t=d;t<=T;t++)f[t]+=f[t-d];return f}
function threshold(ds,C){
 const a=ds[0], B=(a-1)*ds.slice(1).reduce((s,d)=>s+d,0);
 return C.slice(1).every(c=>c>=a-1)&&C[0]>=Math.max(0,...ds.slice(1).map(d=>d-1))&&a*(C[0]+1)>=B
}
let seed=48819;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
let panels=0,positions=0,ie=0,smallFailure=0,scaled=0;
for(let trial=0;trial<2500;trial++){
 let m=1+rnd(5),ds=ints(m).map(()=>1+rnd(8)).sort((a,b)=>a-b);
 let g=ds.reduce(gcd);ds=ds.map(x=>x/g);let a=ds[0], B=(a-1)*ds.slice(1).reduce((s,d)=>s+d,0);
 let ca=Math.max(0,...ds.slice(1).map(d=>d-1),Math.ceil(B/a)-1);
 let C=ds.map((d,i)=>(i? a-1:ca)+rnd(6)); if(trial%4===0){C=ds.map(()=>rnd(6))}
 let f=counts(ds,C),T=f.length-1,u=unlimited(ds,T);
 for(let t=0;t<=T;t++){
  let x=0n;for(let mask=0;mask<1<<m;mask++){let delta=0,sgn=1n;for(let i=0;i<m;i++)if(mask>>i&1){delta+=(C[i]+1)*ds[i];sgn=-sgn}if(delta<=t)x+=sgn*u[t-delta]}
  if(x!==f[t]||f[t]!==f[T-t])throw Error("count");
  ie++;
  if(threshold(ds,C)){if((f[t]>0n)!==(u[t]>0n&&u[T-t]>0n))throw Error("boundary");positions++}
  else if(f[t]===0n&&u[t]>0n&&u[T-t]>0n)smallFailure++;
 }
 panels++;
}
for(let trial=0;trial<500;trial++){
 let ds=ints(1+rnd(4)).map(()=>1+rnd(9)).sort((a,b)=>a-b);let g=ds.reduce(gcd);ds=ds.map(x=>x/g);
 const c=ds.map(()=>1+rnd(3)),a=ds[0],B=(a-1)*ds.slice(1).reduce((s,d)=>s+d,0);
 const k=Math.max(1,Math.ceil((a-1)/Math.min(...c)),Math.ceil(Math.max(0,...ds.slice(1).map(d=>d-1),Math.ceil(B/a)-1)/c[0]));
 let C=c.map(x=>x*k),f=counts(ds,C),T=f.length-1,u=unlimited(ds,T);
 for(let t=0;t<=T;t++){if((f[t]>0n)!==(u[t]>0n&&u[T-t]>0n))throw Error("scaled");scaled++}
}
// Literal product rule: row transfer q, residual b-q.
function literal(N,ds,C){
 const n=N**3;const encode=(u,v,k)=>((u*N+v)*N+k);const coord=i=>[Math.floor(i/(N*N)),Math.floor(i/N)%N,i%N];
 const mul=(i,j)=>{const [u,v,k]=coord(i),[u2,v2,k2]=coord(j);return encode((u+u2)%N,(v+v2+k*u2)%N,(k+k2)%N)};
 const h=encode(1,0,0), b=Array(n).fill(0), fam=[];
 for(let j=0;j<ds.length;j++){let d=ds[j],k=N/d,anchor=encode(0,j,k%N), orb=new Set;
 for(let x=0;x<N;x++)for(let y=0;y<N;y++)orb.add(mul(mul(encode(x,0,0),anchor),encode(y,0,0)));
 if(orb.size!==N*d)throw Error("orbit");
 for(const p of orb){if(fam.some(s=>s.has(p)))throw Error("overlap");b[p]=C[j]}fam.push(orb)}
 function observe(q){let A=Array(n).fill(0),L=Array(n).fill(0),F=Array(n).fill(0),R=Array(n).fill(0);
 for(let y=0;y<n;y++)for(const [x,w] of [[0,b[y]-q[y]],[h,q[y]]]){A[x]+=w;L[y]+=w;F[mul(x,y)]+=w;R[mul(y,x)]+=w}
 return [A,L,F,R]}
 let f=counts(ds,C),T=f.length-1,seen=0;
 for(let t=0;t<=T;t++){let q=Array(n).fill(0);for(let j=0;j<N;j++)q[encode(j,0,0)]=t;let [A,L,F,R]=observe(q);if(A[0]!==N*(T-t)||A[h]!==N*t||L.some((x,i)=>x!==b[i])||F.some((x,i)=>x!==b[i])||R.some((x,i)=>x!==b[i]))throw Error("signed");seen++}
 const q=Array(n).fill(0);let p=0,hit=Array(T+1).fill(0n);
 function rec(j){if(j===ds.length){let [A,L,F,R]=observe(q);if(L.some((x,i)=>x!==b[i])||F.some((x,i)=>x!==b[i])||R.some((x,i)=>x!==b[i])||A[h]%N)throw Error("positive");hit[A[h]/N]++;p++;return}
 for(let z=0;z<=C[j];z++){for(const y of fam[j])q[y]=z;rec(j+1)}}
 rec(0);if(hit.some((x,i)=>x!==f[i]))throw Error("fibre");
 let brute=0;const supp=ints(n).filter(i=>b[i]>0);
 if(supp.length<=12&&supp.every(i=>b[i]<=1)){
 let raw=Array(T+1).fill(0n);
 for(let mask=0;mask<1<<supp.length;mask++){let q=Array(n).fill(0);supp.forEach((p,i)=>{q[p]=(mask>>i)&1});let [A,L,F,R]=observe(q);if(A[h]%N===0&&L.every((x,i)=>x===b[i])&&F.every((x,i)=>x===b[i])&&R.every((x,i)=>x===b[i]))raw[A[h]/N]++;brute++}
 if(raw.some((x,i)=>x!==f[i]))throw Error("literal brute")}
 return [seen,p,brute]
}
let controls=[0,0,0];for(const [N,ds] of [[2,[1]],[2,[1,1]],[2,[2]],[3,[1,3]],[3,[1,1,1]],[4,[1,2]],[6,[2,3]],[6,[1,2,2]],[12,[2,3,4]]])for(let c=1;c<=2;c++){let a=literal(N,ds,ds.map(()=>c));a.forEach((x,i)=>controls[i]+=x)}
console.log({panels,positions,ie,smallFailure,scaled,controls});
