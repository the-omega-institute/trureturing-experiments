// Exact integer (Number only below 2^53, BigInt for large trace moduli).
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b),mod=(x,m)=>(x%m+m)%m;
function ck(b,s){if(!b)throw Error(s)}
function mm(a,b,m){return[(a[0]*b[0]+a[1]*b[2])%m,(a[0]*b[1]+a[1]*b[3])%m,(a[2]*b[0]+a[3]*b[2])%m,(a[2]*b[1]+a[3]*b[3])%m]}
function key(a,t,m){return((((a[0]*m+a[1])*m+a[2])*m+a[3])*2+t)}
function unpack(z,m){let t=z%2;z=(z-t)/2;let d=z%m;z=(z-d)/m;let c=z%m;z=(z-c)/m;let b=z%m;return[(z-b)/m,b,c,d,t]}
function all(m){
 let M=[0,1,1,1],C=[m-1,2%m,0,1],seen=new Map(),D=[],mu;
 for(let l=0;;l++){let k=key(M,l%2,m);if(seen.has(k)){mu=seen.get(k);break}
  seen.set(k,l);D.push(l%2?mm(C,M,m):M);M=mm(M,D[l],m)}
 let Q=[],set=new Set(),out=new Set();
 function add(a,t){let k=key(a,t,m);if(set.has(k))return;set.add(k);Q.push(k);
   let x=a[1],y=a[3],s=t?-1:1;for(let z of [-x,-y,s*y,-s*x])out.add(mod(z,m))}
 add([1,0,0,1],0);
 for(let l=0;l<mu&&out.size<m;l++){let n=Q.length;for(let j=0;j<n;j++){
  let a=unpack(Q[j],m);add(mm(a,D[l],m),1-a[4]);if(out.size===m)break}}
 for(let j=0;j<Q.length&&out.size<m;j++){let a=unpack(Q[j],m);
  for(let l=mu;l<D.length;l++){add(mm(a,D[l],m),1-a[4]);if(out.size===m)break}}
 return {mu,period:D.length-mu,states:Q.length,out:[...out].sort((a,b)=>a-b)}
}
function tm(n){let s=1;for(;n;n=Math.floor(n/2))if(n%2)s=-s;return s}
function parityVal(n){let b=0;while(n%2===0){b=1-b;n/=2}return b}
function brute(M,n){let a=0n,b=1n,S=new Set([a,b]);for(let k=2;k<=n;k++){let c=mod(BigInt(tm(k))*b+a,M);a=b;b=c;S.add(c)}return S}
let bad=[],states=0,bruteChecks=0;
for(let m=2;m<=100;m++){let r=all(m);states+=r.states;
 if(r.out.length<m)bad.push([m,Array.from({length:m},(_,i)=>i).filter(i=>!r.out.includes(i))]);
 if(m<=20||[33,54,66,83,99,100].includes(m)){
   let S=brute(BigInt(m),16383);for(let x of S){ck(r.out.includes(Number(x)),'literal prefix containment');bruteChecks++}
   if(r.out.length<m)ck(S.size===r.out.length,'full exception seen by direct recurrence')
 }}
ck(eq(bad.map(x=>x[0]),[33,54,66,83,99]),'all 99 moduli');
const expected=[6,17,12,38,66];ck(eq(bad.map(x=>x[1].length),expected),'missing sizes');
const mult=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]];
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function strip(M,P){let S=new Set();for(let b=0;b<2;b++){let x=2n*BigInt(b),y=1n;for(let r=0;r<P;r++){
 let t=BigInt((b?-1:1)*tm(r));for(let z of [-x,-y,t*y,-t*x])S.add(mod(z,M));let a=BigInt(2*parityVal(r+1));[x,y]=[(a*x+y)%M,(x+y)%M]}}return S}
let T=[0n,1n,1n,1n],C=[-1n,2n,0n,1n],tau=1n,xi=3n,carry=[],stripChecks=0,pairChecks=0;
for(let j=0;j<=4;j++){
 ck(T[0]+T[3]===tau,'tau trace');let CT=mult(C,T);ck(CT[0]+CT[3]===xi,'xi trace');
 ck(T[0]*T[3]-T[1]*T[2]===-1n,'det T');
 const M=tau*tau+2n,P=2*4**(j+1);for(let row of carry){ck(gcd(M,row.M)===1n,'pairwise coprime');pairChecks++}
 let U=mult(T,T);T=mult(mult(U,C),U);[tau,xi]=[tau*M*xi,(tau*xi)**2n+2n];
 ck(tau%M===0n,'next trace divisor');
 const S=strip(M,P),B=brute(M,16*P+3);
 ck(S.size<=8*P,'support bound');ck(S.size===B.size,'both strips actual');for(let z of B){ck(S.has(z),'literal strip equality');stripChecks++}
 if(M<=100n){let r=all(Number(M));ck(r.out.length===S.size&&r.out.every(x=>S.has(BigInt(x))),'small closure/strip')}
 carry.push({M,P,count:S.size});
}
console.log({moduli:99,states,bruteChecks,bad,tracePanels:carry.length,pairChecks,stripChecks,collapse:carry.map(r=>[r.M.toString(),r.P,r.count])});
