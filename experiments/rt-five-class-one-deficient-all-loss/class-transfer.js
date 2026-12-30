// Exact rational controls; aggregate strict/floor and square-pivot identities.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return [a/g,b/g]};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);
const div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const eq=(a,b)=>a[0]*b[1]===a[1]*b[0];
const le=(a,b)=>a[0]*b[1]<=a[1]*b[0];
const sum=a=>a.reduce(add,Q(0));
let n=0;
for(let a=1;a<=20;a++)for(let b=1;b<=15;b++){
  const r=[Q(a),Q(a+1)],s=[Q(a+2),Q(a+3)],A=[Q(b,b+1),Q(1,b+1)],B=[Q(1,3),Q(2,3)],t=Q(3,5),K=Q(1,a+3);
  const ai=sum(A.map((v,i)=>div(v,r[i]))),bj=sum(B.map((v,j)=>mul(v,s[j])));
  const literal=sum(A.flatMap((v,i)=>B.map((w,j)=>mul(mul(v,w),mul(mul(t,K),div(s[j],r[i]))))));
  if(!eq(literal,mul(mul(t,K),mul(ai,bj))))throw Error("weighted strict");n++;
  const floorK=div(r[0],s[1]);
  if(!le(mul(floorK,mul(ai,bj)),Q(1)))throw Error("floor upper");n++;
  const p=[Q(a),Q(b),Q(a+b),Q(a+b+1)],al=[ai,Q(1,2),Q(1,3),Q(1,4)],be=[Q(2),Q(3),bj,Q(5)],U=p.map((v,i)=>div(v,al[i])),V=p.map((v,i)=>div(v,be[i]));
  const f=(i,j,C)=>mul(div(C,t),mul(U[i],V[j]));
  if(!eq(div(mul(f(0,2,Q(6,5)),f(1,3,Q(7,5))),mul(f(0,3,Q(4,5)),f(1,2,Q(3,5)))),Q(7,2)))throw Error("pivot product");n++;
}
console.log("PASS",n);
