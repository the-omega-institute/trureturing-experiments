// Exact benign number-theory replay for prescribed-twist golden ray conductors.
// Literal arithmetic in Z/p^k and split golden p-adic digit lifts; no field/class-group computation.
const A=(v,m)=>{if(!v)throw Error(m)};
const pwr=(p,n)=>p**BigInt(n),mod=(x,m)=>(x%m+m)%m;
const vp=(x,p,c)=>{if(x===0n)return c+1;let v=0;while(v<=c&&x%p===0n){x/=p;v++}return v};
function powmod(x,n,m){let r=1n;x=mod(x,m);while(n){if(n&1n)r=r*x%m;x=x*x%m;n>>=1n}return r}
function inv(x,m){let [a,b,s,t]=[mod(x,m),m,1n,0n];while(b){let q=a/b;[a,b,s,t]=[b,a%b,t,s-q*t]}A(a===1n,"inverse");return mod(s,m)}
function coleman(p,n,b,c){
 const u=Math.min(vp(b,p,n),vp(c,p,n)+1),vc=vp(c,p,n);
 if(u===0 || (u<n&&vp(b-p*c,p,n)>u))return (p+1n)*pwr(p,n-u-1);
 if((u>=1&&u<n)||(u===n&&u===vc+1))return 2n*pwr(p,n-u);
 return 0n;
}
const threshold=(p,n)=>[{C:0n,type:0,i:0},{C:1n,type:0,i:0},...Array.from({length:n},(_,j)=>[{C:2n*pwr(p,j),type:1,i:j+1},{C:(p+1n)*pwr(p,j),type:2,i:j+1}]).flat()];
let panels=0,pairs=0,checks=0,sizeChecks=0,actualPairs=0,localCoordinates=0;
function panel(p,n,k,D,c0,c1,isActual=false){
 const M=pwr(p,k),lambda=mod(1n-p*c0,M),R=mod(p*c1*inv(lambda,M),M),mult=pwr(p,n-k);
 const lev=threshold(p,n),counts=lev.map(()=>0n);
 for(let a=0n;a<M;a++)for(let e=0n;e<M;e++){
  let b=mult*a,c=mult*mod(c0*a+c1*e,M),f=coleman(p,n,b,c);pairs++;if(isActual)actualPairs++;
  for(let j=0;j<lev.length;j++){
   const {C,type,i}=lev[j];let s=k-i,dv=(z,t)=>z%pwr(p,Math.max(0,t))===0n;let rect;
   if(type===0)rect=a===0n&&dv(e,k-D);
   if(type===1)rect=dv(a,s+1)&&dv(e,s-D);
   if(type===2){
     if(i===n)rect=true;
     else{
       const raw=dv(a,s)&&dv(lambda*a-p*c1*e,s+1);
       rect=dv(a-R*e,s+1)&&dv(e,s-D-1);
       A(raw===rect,"literal shear identity");
     }
   }
   A(rect===(f<=C),"Coleman membership equivalence");if(rect)counts[j]++;checks++;
  }
 }
 for(let j=0;j<lev.length;j++){
   let {type,i}=lev[j],x;
   if(type===0)x=Math.min(k,D);
   else if(type===1)x=Math.min(k,i-1)+Math.min(k,D+i);
   else if(i===n)x=2*k;
   else x=Math.min(k,i-1)+Math.min(k,D+i+1);
   A(counts[j]===pwr(p,x),"closed cardinality");sizeChecks++;
 }
 panels++;
}
for(const p0 of [3,5,7,11])for(let k=1;k<=4;k++){
 let p=BigInt(p0),M=pwr(p,k);if(M>180n)continue;
 for(let n=k;n<=k+2;n++)for(let D=0;D<=k;D++)
 for(const w of [1n,2n])for(const c0 of [0n,1n,p+1n]){
  const c1=mod(w*pwr(p,D),M);panel(p,n,k,D,c0,c1);
 }
}
// Actual split golden coordinate extraction by integer digit lifting, not floating point.
function liftRoot(p,r,n){let m=p;for(let s=1;s<n;s++){let found=null;for(let d=0n;d<p;d++){let z=r+d*m;if((z*z-z-1n)%(m*p)===0n){A(found===null,"root unique");found=z}}A(found!==null,"root exists");r=found;m*=p;}return r;}
function principalCoordinate(p,u,k){
 const m=pwr(p,k+1),y=powmod(u,p-1n,m),base=powmod(1n-p,p-1n,m);
 let c=0n,q=1n;
 for(let i=1;i<=k;i++){let m0=pwr(p,i+1),found=null;for(let d=0n;d<p;d++){
   let z=c+d*q;if(powmod(base,z,m0)===y%m0){A(found===null,"principal digit unique");found=z}
 }A(found!==null,"principal digit exists");c=found;q*=p;}
 A(powmod(base,c,m)===y,"principal coordinate exact");return c;
}
const primes=[];for(let x=7;x<=199;x++){let okay=true;for(let d=2;d*d<=x;d++)if(x%d===0)okay=false;if(okay&&(x%5===1||x%5===4))primes.push(x)}
for(const p0 of primes){
 const p=BigInt(p0);let r0=null,pi=null;
 for(let a=-100;a<=100&&!pi;a++)for(let b=-100;b<=100;b++)if(Math.abs(a*a+a*b-b*b)===p0){pi=[BigInt(a),BigInt(b)];break}
 A(pi!==null,"small actual split generator");
 for(let x=0n;x<p;x++)if((x*x-x-1n)%p===0n&&mod(pi[0]+pi[1]*x,p)===0n){r0=x;break}
 A(r0!==null,"selected split ideal");
 let fa=0n,fb=1n;for(let i=0;i<p0-1;i++)[fa,fb]=[fb,fa+fb];
 let D=vp(fa,p,100)-1;A(D>=0,"actual golden depth");
 for(let k=1;k<=3;k++){
   const M=pwr(p,k),m=pwr(p,k+1),q=pwr(p,k+2);if(M>220n)continue;
   const r=liftRoot(p,r0,k+2),rr=mod(1n-r,q),[a,b]=pi;
   const P=mod(a+b*r,q),Q=mod(a+b*(1n-r),q);A(P%p===0n&&P% (p*p)!==0n&&Q%p!==0n,"actual valuation");
   const s1=mod((P/p)*inv(Q,m),m),s2=mod(Q*inv(P/p,m),m);
   const c0=principalCoordinate(p,s1,k),cc0=principalCoordinate(p,s2,k);
   const c1=principalCoordinate(p,r,k),cc1=principalCoordinate(p,rr,k);
   A(mod(c0+cc0,M)===0n&&mod(c1+cc1,M)===0n,"actual reflection both coordinates");
   A(Math.min(vp(c1,p,k),k)===Math.min(D,k),"actual d valuation");
   localCoordinates+=4;
   for(let n=k;n<=k+1;n++)panel(p,n,k,D,c0,c1,true);
 }
}
console.log(JSON.stringify({panels,pairs,checks,sizeChecks,actualPairs,localCoordinates,splitPrimes:primes.length}));
