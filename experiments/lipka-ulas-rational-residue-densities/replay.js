const mod=(x,m)=>(x%m+m)%m;
function ck(x,s){if(!x)throw Error(s)}
function mm(a,b,m){return[(a[0]*b[0]+a[1]*b[2])%m,(a[0]*b[1]+a[1]*b[3])%m,(a[2]*b[0]+a[3]*b[2])%m,(a[2]*b[1]+a[3]*b[3])%m]}
function key(a,t,m){return((((a[0]*m+a[1])*m+a[2])*m+a[3])*2+t)}
function unpack(z,m){let t=z%2;z=(z-t)/2;let d=z%m;z=(z-d)/m;let c=z%m;z=(z-c)/m;let b=z%m;return[(z-b)/m,b,c,d,t]}
function tm(n){let s=1;for(;n;n=Math.floor(n/2))if(n%2)s=-s;return s}
function ev(n){let b=0;while(n%2===0){n/=2;b=1-b}return b}
function vals(a,m){let x=a[1],y=a[3],s=a[4]?-1:1;return [-x,-y,s*y,-s*x].map(z=>mod(z,m))}
function countAdd(M,k,c){M.set(k,(M.get(k)??0n)+c)}
let supportChecks=0,stationary=0,massChecks=0,literal=0;
function full(m){
 let M=[0,1,1,1],C=[m-1,2%m,0,1],seen=new Map(),D=[],mu;
 for(let l=0;;l++){let k=key(M,l%2,m);if(seen.has(k)){mu=seen.get(k);break}
  seen.set(k,l);D.push(l%2?mm(C,M,m):M);M=mm(M,D[l],m)}
 const I=key([1,0,0,1],0,m),gen=D.slice(mu);
 function next(k,d){let a=unpack(k,m);return key(mm(a,d,m),1-a[4],m)}
 let Q=[I],K=new Set(Q);for(let k of Q)for(let d of gen){let q=next(k,d);if(!K.has(q)){K.add(q);Q.push(q)}}
 let H=Q.length;
 function step(P,d){let W=new Map(P);for(let [k,c] of P)countAdd(W,next(k,d),c);return W}
 let P=new Map([[I,1n]]);for(let l=0;l<mu;l++)P=step(P,D[l]);
 ck([...P.values()].reduce((a,b)=>a+b,0n)===(1n<<BigInt(mu)),'preperiod mass');
 let cls=new Map(),weights=[],lists=[];
 for(let [k,c] of P){if(!cls.has(k)){let a=unpack(k,m),id=weights.length;weights.push(0n);lists.push([]);
  for(let g of Q){let b=unpack(g,m),q=key(mm(a,b,m),a[4]^b[4],m);ck(!cls.has(q),'distinct cosets');cls.set(q,id);lists[id].push(q)}
 }weights[cls.get(k)]+=c}
 let num=Array(m).fill(0n);
 for(let [k,id] of cls){for(let z of vals(unpack(k,m),m))num[z]+=weights[id];supportChecks++;
  for(let d of gen){ck(cls.get(next(k,d))===id,'stationary coset');stationary++}}
 let den=4n*(1n<<BigInt(mu))*BigInt(H);ck(num.reduce((a,b)=>a+b,0n)===den,'density total');
 // Literal prefix multiplicities from 2^l indices using the original paired recurrence.
 for(let l=mu;l<mu+Math.min(gen.length+2,6);l++){
  let mass=Array(weights.length).fill(0n);for(let [k,c] of P)mass[cls.get(k)]+=c;
  for(let j=0;j<weights.length;j++){ck(mass[j]===weights[j]*(1n<<BigInt(l-mu)),'exact dyadic coset mass');massChecks++}
  P=step(P,D[mu+(l-mu)%gen.length]);
 }
 // Independently build actual V(k),t_k for a full prefix up to l=11; check coset membership and support.
 let V=[1,0,0,1];for(let k=0;k<2048;k++){
  if(k)V=mm([2*ev(k),1,1,1],V,m);
  let q=key(V,tm(k)<0?1:0,m);ck(cls.has(q),'literal paired state');
  for(let a of vals(unpack(q,m),m)){ck(num[a]>0n,'literal positive support');literal++}
 }
 return {den,num,H,mu,L:gen.length};
}
let panels=[],small=new Map();
for(let m of [2,3,4,5,7,11,13,17,19,33,54,66,83,99]){
 let r=full(m);small.set(m,r);panels.push([m,r.H,r.mu,r.L,r.den.toString(),r.num[0].toString(),r.num.filter(x=>x>0n).length]);
}
ck(small.get(2).num[0]*3n===small.get(2).den,'mod2 density 1/3');
function strip(M,P){let S=new Map();for(let b=0;b<2;b++){let x=2n*BigInt(b),y=1n;for(let r=0;r<P;r++){
 let t=BigInt((b?-1:1)*tm(r));for(let z of [-x,-y,t*y,-t*x])countAdd(S,mod(z,M),1n);let a=BigInt(2*ev(r+1));[x,y]=[(a*x+y)%M,(x+y)%M]}}return S}
let tau=1n,xi=3n,intervals=0,stripOutputs=0,collapses=[];
for(let j=0;j<=3;j++){let M=tau*tau+2n,P=2*4**(j+1),den=BigInt(8*P),rho=strip(M,P);
 [tau,xi]=[tau*M*xi,(tau*xi)**2n+2n];
 ck([...rho.values()].reduce((a,b)=>a+b,0n)===den,'strip mass');
 if(M<=100n){let a=small.get(Number(M));for(let i=0;i<Number(M);i++){ck((rho.get(BigInt(i))??0n)*a.den===a.num[i]*den,'strip law equals group law');stripOutputs++}}
 // Literal h sequence up to 80P; exact TV count discrepancy on arbitrary starts and lengths.
 let h=[0n,1n];for(let n=2;n<80*P;n++)h.push(mod(BigInt(tm(n))*h[n-1]+h[n-2],M));
 for(const A of [0,1,3,P-1,P+7,4*P+1,9*P-2,13*P+5])
 for(const N of [1,7,P-1,P+1,3*P+9,9*P+11,31*P+1,63*P-3]){
  let cnt=new Map();for(let n=A;n<A+N;n++)countAdd(cnt,h[n],1n);
  let tv=0n;for(let [q,v] of rho){let z=(cnt.get(q)??0n)*den-BigInt(N)*v;tv+=z<0n?-z:z;cnt.delete(q)}
  ck(cnt.size===0,'no residue outside proved support');ck(tv<=2n*den*BigInt(12*P+8),'exact interval TV bound');intervals++;
 }
 collapses.push([M.toString(),P,rho.size,rho.get(0n).toString()]);
}
console.log({panels,supportChecks,stationary,massChecks,literal,stripOutputs,intervals,collapses});
