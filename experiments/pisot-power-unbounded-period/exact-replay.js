// Exact finite-field replay and algebraic greedy orbit controls.
// Run with Node.js; all finite-field products below 5000 use exact integers
// (safe under 2^53). Greedy orbit computations use BigInt exclusively.
function prime(n){for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1}
function power(a,k,m){let r=1;while(k){if(k%2)r=r*a%m;a=a*a%m;k=Math.floor(k/2)}return r}
let records=[],nchecks=0;
for(let p=5;p<5000;p+=23){
  if(!prime(p))continue;
  let roots=[];
  for(let a=0;a<p;a++)if(((a*a%p)*a-a-1+p)%p===0)roots.push(a);
  if(roots.length!==1)throw Error("root count");
  let a=roots[0],C=(a*a-1+p)%p;
  let D=(4-3*a*a)%p;D=(D+p)%p;
  if(power(D,(p-1)/2,p)!==p-1)throw Error("quadratic discriminant");
  let mod=x=>((x%p)+p)%p;
  // F_(p²)=F_p[X]/(X²+aX+C). The quadratic roots are X and -a-X.
  let mul=([x,y],[z,w])=>[mod(x*z-C*y*w),mod(x*w+y*z-a*y*w)];
  let pow=(v,k)=>{let r=[1,0];while(k){if(k%2)r=mul(r,v);v=mul(v,v);k=Math.floor(k/2)}return r};
  let B=pow([0,1],p+1),c=pow([mod(-a),p-1],p+1);
  if(B[0]!==c[0]||B[1]||c[1])throw Error("collision");
  if(a*B[0]%p!==1)throw Error("norm");
  let t=1;while(power(a,t,p)!==1)t++;
  if((p-1)%t)throw Error("order");
  records.push([p,a,p+1,B[0],t]);nchecks+=5
}
console.log(JSON.stringify({primeCount:records.length,nchecks,sample:records.slice(0,8),largest:[...records].sort((x,y)=>y[4]-x[4]).slice(0,5)}));
// Algebraic greedy orbit in Z[β], β³=β+1.
function mul([a,b,c],[d,e,f]){let t0=a*d,t1=a*e+b*d,t2=a*f+b*e+c*d,t3=b*f+c*e,t4=c*f;return [t0+t3,t1+t3+t4,t2+t4]}
function pwr(x,k){let r=[1n,0n,0n];while(k){if(k%2)r=mul(r,x);x=mul(x,x);k=Math.floor(k/2)}return r}
function rootInterval(bits){let D=1n<<BigInt(bits),D2=D*D,D3=D2*D;let l=D,h=2n*D;while(h-l>1n){let m=(h+l)/2n;if(m*m*m-m*D2-D3>0n)h=m;else l=m}return {D,D2,l,h}}
function fl(x,I){let [a,b,c]=x;if(!b&&!c)return a;let {D,D2,l,h}=I;let lo=a*D2+b*(b>=0n?l:h)*D+c*(c>=0n?l*l:h*h);let hi=a*D2+b*(b>=0n?h:l)*D+c*(c>=0n?h*h:l*l);let div=a=>a>=0n?a/D2:(a-D2+1n)/D2;let u=div(lo),v=div(hi);if(u!==v)throw Error("need refine");return u}
let out=[];
for(let [n,min] of [[6,4],[98,32],[282,40],[374,372],[420,209],[558,278]]){
 let B=pwr([0n,1n,0n],n),I=rootInterval(4*n+100),x=[-1n,1n,0n],seen=new Map(),T=0;
 while(T<20000){
  let key=x.toString();
  if(seen.has(key)){
   let period=T-seen.get(key);
   if(period%min!==0)throw Error("period divisibility");
   out.push({n,pre:seen.get(key),period,min,divisible:true});break;
  }
  seen.set(key,T);x=mul(B,x);let d=fl(x,I);x[0]-=d;T++;
 }
 if(T===20000)out.push({n,min,lower:"no cycle in 20000"})
}
console.log(JSON.stringify(out));
// Expected: 32 primes, nchecks 160; n=6 preperiod0, period4;
// n=98,282,374,420,558 no repeat through 20000. Exact lower bounds do
// not rely on orbit truncation.
