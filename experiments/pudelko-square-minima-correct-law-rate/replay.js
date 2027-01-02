// Exact finite controls for the corrected bilateral Fibonacci square-window law.
const L=[2n,1n];for(let j=2;j<100;j++)L.push(L[j-1]+L[j-2]);
const abs=x=>x<0n?-x:x;
function fl(a,b){let q=a/b;if(a<0n&&a%b)q--;return q}
const ce=(a,b)=>-fl(-a,b);
function check(c,m){if(!c)throw Error(m)}
function count(N,n){if(n<=0)n=1-n;let s=0n,K=BigInt(N);
 if(n===1){for(let y=1n;y<=K;y++)s+=y/2n+y/3n+1n}
 else if(n===2){for(let x=1n;x<=K;x++)s+=(2n*x<K?2n*x:K)-ce(3n*x,4n)+1n}
 else{let a=-L[n],b=L[n+1],c=-L[n-2],d=L[n-1];if(a*d>c*b)[a,b,c,d]=[c,d,a,b];check(c*b-a*d===5n,"slope determinant");for(let x=1n;x<=K;x++)s+=fl(c*x,d)-ce(a*x,b)+1n}
 return 2n*s}
function seq(x,y,M,sg=1n){let v=Array(2*M+1).fill(0n);v[M]=x;v[M+1]=y;for(let j=M+2;j<v.length;j++)v[j]=sg*v[j-1]+v[j-2];for(let j=M-1;j>=0;j--)v[j]=v[j+2]-sg*v[j+1];return v}
let radii=0,seeds=0,minChecks=0,parityChecks=0,counts=0,ties=0,rate=0,boundaries=0,reflection=0,tailErrors=0,sig=0;
for(let N of Array.from({length:30},(_,i)=>i+1)){
 let K=3;while(L[K]<=3n*BigInt(N))K++;let M=K+5,C=Array(2*M+1).fill(0n),E=C.slice(),J=C.slice(),B=BigInt(N);
 for(let x=-B;x<=B;x++)for(let y=-B;y<=B;y++){
  if(x===0n&&y===0n)continue;seeds++;
  let v=seq(x,y,M),w=seq(x,-y,M,-1n),a=v.map(abs);check(a.every((x,j)=>x===abs(w[j])),'parity');parityChecks+=a.length;
  // Certify the two infinite tails independently by terminal same/opposite sign growth.
  check(v.at(-1)*v.at(-2)>0n&&abs(v.at(-1))>abs(v.at(-2)),'forward tail');check(v[0]*v[1]<0n&&abs(v[0])>abs(v[1]),'backward tail');
  let m=a.reduce((x,y)=>x<y?x:y),loc=[];for(let j=0;j<a.length;j++){let u=v[j],next=j+1<v.length?v[j+1]:v[j]+v[j-1];let inCone= u===0n||(u>0n?(next>=3n*u||next<=-2n*u):(next<=3n*u||next>=-2n*u));check(inCone===(a[j]===m),'exact cone '+[N,x,y,j-M]);minChecks++;
   if(a[j]===m){C[j]++;loc.push(j);check(j-M<=K&&j-M>=1-K,'support')}}
  check(loc.length===1||loc.length===2,'ties');if(loc.length===2){ties++;check(loc[1]-loc[0]===2,'tie separation')};E[loc[0]]++;J[loc.at(-1)]++;
 }
 for(let j=0;j<C.length;j++){check(C[j]===count(N,j-M),'count '+[N,j-M,C[j],count(N,j-M)]);check(C[j]===count(N,1-(j-M)),'reflection');counts++}
 for(let n=0;n<M;n++){let j=n+M,a1,a2;if(n===0){a1=2n;a2=3n}else if(n===1){a1=3n;a2=2n}else if(n===2){a1=4n;a2=2n}else{a1=L[n+1];a2=L[n-1]};check(E[j]===C[j]-2n*(B/a2),'earliest ray');check(J[j]===C[j]-2n*(B/a1),'latest ray');boundaries+=2;let reflected=1-n+M;if(reflected>=0&&reflected<J.length){check(E[j]===J[reflected]&&J[j]===E[reflected],'earliest/latest reflection');reflection+=2};if(n>=3){let W=4n*B*(B+1n),den=4n*a1*a2;let EE=abs(E[j]*den-5n*W-4n*B*(a2-a1));check(EE<=den*(2n*(a1+a2)+2n),'earliest first-order error');let JJ=abs(J[j]*den-5n*W+4n*B*(a2-a1));check(JJ<=den*(2n*(a1+a2)+2n),'latest first-order error');tailErrors+=2}}
 let W=(2n*B+1n)**2n-1n;check(E.reduce((a,b)=>a+b,0n)===W&&J.reduce((a,b)=>a+b,0n)===W,'earliest/latest mass');check(E[M]===C[M]-2n*(B/3n),'earliest at0');
 if(N%6===0){let t=B/6n;check(C[M]===30n*t*t+10n*t,'prior count equality');check(E[M]===30n*t*t+6n*t,'earliest exact');check(24n*E[M]-5n*W===24n*t,'sharp discrepancy');rate++}
 radii++;
}
// Exact telescoping of the absolute first-order constants.
function gcd(a,b){return b?gcd(b,a%b):abs(a)}
function plus([a,b],[c,d]){let x=a*d+b*c,y=b*d,k=gcd(x,y);return [x/k,y/k]}
let s=[0n,1n],tel=0;for(let n=3;n<=40;n++){s=plus(s,[L[n+1]-L[n-1],4n*L[n-1]*L[n+1]]);let t=plus([7n,48n],[-1n,4n*L[n]]);t=plus(t,[-1n,4n*L[n+1]]);check(s[0]*t[1]===s[1]*t[0],'telescoping');tel++}
let c=plus(plus([1n,24n],[1n,16n]),[7n,48n]);check(c[0]*4n===c[1],'leading TV constant');
console.log('PASS', {radii,seeds,minChecks,parityChecks,counts,ties,rate,boundaries,reflection,tailErrors,tel,constant:c.map(String)});
