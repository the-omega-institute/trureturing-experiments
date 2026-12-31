// Exact Gaussian inverse-power congruence classification replay.
// Node >=18; no floating-point field arithmetic and no external dependencies.
"use strict";
const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
const mod=(a,m)=>(a%m+m)%m;
const mul=([a,b],[c,d],m)=>[mod(a*c-b*d,m),mod(a*d+b*c,m)];
const add=([a,b],[c,d],m)=>[mod(a+c,m),mod(b+d,m)];
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
function inv(a,m){let r=m,s=mod(a,m),u=0n,v=1n;while(s){const q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v]}assert(r===1n,"nonunit");return mod(u,m)}
function gi(a,b,m){let c=inv(a*a+b*b,m);return [mod(a*c,m),mod(-b*c,m)]}
function pow(a,k,m){let r=[1n,0n];while(k){if(k%2n)r=mul(r,a,m);k/=2n;a=mul(a,a,m)}return r}
function bin(n,t){let b=1n;for(let i=1n;i<=t;i++)b=b*(n+1n-i)/i;return b}
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true}
let panels=0,terms=0,fails=0,splitFails=0,inertFails=0,deepCases=0;
function panel(p,k,S){
 const P=BigInt(p),K=BigInt(k),t=(4n-K%4n)%4n,J=K+t,m=P**(t+1n),i2=inv(2n,m);
 const C=J%(P-1n)!==0n?0n:p%4===1?3n:2n-(J%(P*P-1n)===0n?1n:0n);
 const b=bin(J-1n,t),w=[P*i2,P*i2],sc=mod((t%2n?-1n:1n)*C*b,m);
 const pred=mul(pow(w,t,m),[sc,0n],m),actual=S.map(x=>mod(x,m));
 assert(eq(actual,pred),"formula p="+p+" k="+k);
 const iszero=eq(actual,[0n,0n]);
 assert(iszero===(mod(C*b,P)===0n),"iff");
 if(!iszero){fails++;if(p%4===1)splitFails++;else inertFails++}
 if(25*p>29*k&&p>17)assert(iszero,"sharp bound");
 panels++;
 return actual;
}
for(let p=3;p<=47;p+=2)if(prime(p)){
 const P=BigInt(p),m=P**4n,units=[];
 for(let a=1;a<p;a++)for(let b=1;b<p;b++)if((a*a+b*b)%p)units.push(gi(BigInt(a),BigInt(b),m));
 let vals=units.map(()=>[1n,0n]);
 for(let k=1;k<=4*p+4;k++){
  let S=[0n,0n];
  for(let u=0;u<units.length;u++){vals[u]=mul(vals[u],units[u],m);S=add(S,vals[u],m)}
  terms+=units.length;
  const actual=panel(p,k,S);
  if(p===29&&k===25)assert(eq(actual,[634114n,73167n]),"protected witness");
  if(p===19&&k===36)assert(eq(actual,[2n,0n]),"inert witness");
 }
 for(let d of [-3,-2,-1,0,1,2,3])for(let h of [p*p-1,p*(p-1),2*p*(p-1)]){
  const k=h+d;if(k<=0)continue;
  let S=[0n,0n];for(const u of units)S=add(S,pow(u,BigInt(k),m),m);
  terms+=units.length;panel(p,k,S);deepCases++;
 }
}
console.log(JSON.stringify({status:"PASS",panels,terms,fails,splitFails,inertFails,deepCases}));
