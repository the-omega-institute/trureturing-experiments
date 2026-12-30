// Exact outward-rounded fixedpoint interval certificate, scale 10^6.
const Q=1000000n,C=x=>BigInt(x),up=(a,b)=>(a*b+Q-1n)/Q,dn=(a,b)=>a*b/Q,du=(a,b)=>(a*Q+b-1n)/b,dd=(a,b)=>a*Q/b,max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b;
const sqU=x=>up(x,x),sqL=x=>dn(x,x);let count=0,panels=0,split=0,depmax=0;
function ck(x){if(!x)throw Error("assert "+count);count++}
function sqrtL(x){if(x<0n)return -1n;let N=x*Q,a=0n,b=2000001n;while(b-a>1n){let c=(a+b)/2n;if(c*c<=N)a=c;else b=c;}return a;}
const A=1280000n,l=883800n,r=1131400n,d=20834n,t=Q-d,Z=490000n; // A rounds 4/3 upward, d rounds 1/61 upward.
ck(A===1280000n);ck(d*48n>Q);ck(sqU(l)<dd(Q,A));ck(sqL(r)>A);
// exact physical denominator at a<=4/3,m>=9,k>=2: (33*7/4+4)=247/4>61
ck(25n*(Q+dd(Q,A))+4n*Q>48n*Q);
// opposing middle bound and nonouter via P-dependent square difference:
// (1+Pz)^2−2aP(1−z) >= 1 + P[2z−2a(1−z)] + P²z².
// simpler use minimum at P=0 lower via completing square (linear coefficient >=−.38, z²>=.2401); difference >.84, minus a(r−l)^2 <.112.
let op=2n*Q-dd(Q+Z,A);ck(up(sqU(du(op,2n*Q)),Q)+du(d,t)<Q);
let b=2n*up(A,Q-Z)-2n*Z;ck(b>0n);ck(Q-du(sqU(b),4n*sqL(Z))-up(A,sqU(r-l))>0n);
// sorted endpoint bins E1,E2; sorted middle norms V1,V2, independent of geometric X/Y names.
function evalbox(B){
 let [[e1,E1],[e2,E2],[m1,M1],[m2,M2],[s,S]]=B;
 let Pmin=dn(e1,e2),Pmax=up(E1,E2),R=e1+e2,dr=max(0n,E2-e1),c=sqrtL(Q-sqU(S)),Dmax=sqU(M2),DE=Dmax-sqL(m1);
 let b=dn(c,R)-up(up(d,Pmax),M2);if(b<=0n)return null;
 let deficit=Q-dn(dn(t,Pmin),Q-2n*sqU(S)),N=max(Pmax-Q,deficit)+up(up(up(d,Pmax),Dmax),sqU(S))+up(up(dr,M2),S);
 let M=du(N,b),V=sqrtL(sqL(m1)-sqU(M)),V2=sqrtL(sqL(m2)-sqU(M));if(V<=0n||V2<=0n)return null;
 let bd=dn(c,R)-up(up(d,Pmax),2n*M);if(bd<=0n)return null;
 let D=du(up(up(up(d,Pmax),DE),S)+up(dr,M1+M2),bd), L=dn(dn(t,e2),V+V2-D);if(V+V2<=D||L<=0n)return null;
 let U=Q+sqU(M)-dn(V,V2);return {M,L,U};
}
function recurse(B,depth){panels++;if(B[0][0]>B[1][1]||B[2][0]>B[3][1]){count++;return;}depmax=Math.max(depmax,depth);let z=evalbox(B);if(z&&z.U<dn(z.L,B[4][0])){count++;return;}if(depth>=24)throw Error("unresolved "+B.map(x=>x.join(":")).join(",")+" "+JSON.stringify(z,(_,v)=>typeof v==="bigint"?String(v):v));let idx=0;for(let k=1;k<5;k++)if(B[k][1]-B[k][0]>B[idx][1]-B[idx][0])idx=k;let [lo,hi]=B[idx],mid=(lo+hi)/2n;if(mid===lo||mid===hi)throw Error("small");let b0=B.slice(),b1=B.slice();b0[idx]=[lo,mid];b1[idx]=[mid,hi];split++;recurse(b0,depth+1);recurse(b1,depth+1);}
let N=5n,breaks=Array.from({length:6},(_,i)=>l+(r-l)*BigInt(i)/N),bins=Array.from({length:5},(_,i)=>[breaks[i],breaks[i+1]]);let close=0n;
for(let i=0;i<5;i++)for(let j=i;j<5;j++)for(let k=0;k<5;k++)for(let h=k;h<5;h++){
 let B=[bins[i],bins[j],bins[k],bins[h],[210000n,210000n]],z=evalbox(B);ck(z!==null);close=max(close,z.M);
 for(let s=210000n;s<505000n;s+=10000n){let BB=B.slice();BB[4]=[s,min(505000n,s+10000n)];recurse(BB,0);}
}
let s=210000n,c=sqrtL(Q-sqU(s)),V=sqrtL(dd(Q,A)-sqU(close));ck(V>close);ck(du(close+up(r,s),l)<Q-2n*sqU(s));let den=dn(l,c)-du(up(up(close,r),s),V);ck(den>0n);let K=du(up(close,Q+du(r,V)),den),kap=up(K,Q+up(d,A));ck(up(kap,A)+sqU(kap)<Q);
console.log("PASS",count,panels,split,depmax,String(close),String(kap));
