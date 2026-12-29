// Exact rational replays for the rank-two two-orthobases obstruction.
// Panel focused
(()=>{
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b===0n?abs(a):gcd(b,a%b);
const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d};const g=gcd(n,d);return [n/g,d/g]};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>F(-a[0],a[1]), sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]), div=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
const cmp=(a,b)=>{let v=a[0]*b[1]-b[0]*a[1];return v>0n?1:v<0n?-1:0};
const eq=(a,b)=>cmp(a,b)===0, zero=F(0), one=F(1);
const scale=(a,u)=>u.map(x=>mul(a,x)), dot=(u,v)=>add(mul(u[0],v[0]),mul(u[1],v[1])), cross=(u,v)=>sub(mul(u[0],v[1]),mul(u[1],v[0]));
function check(x,m){if(!x)throw Error(m)}
const gain=(a,b)=>cmp(a,b)>=0?div(a,b):div(b,a);
let panels=0,valid=0,reject=0,signCases=0,balanced=0,gaugeCases=0,oppositeProductChecks=0,oneFeasible=0,bothFeasible=0;
for(let k=2;k<=9;k++){
 const c=F(k*k-1,k*k+1),s=F(2*k,k*k+1),dirs=[[one,zero],[c,s],[zero,one],[neg(s),c]];
 check(eq(add(mul(c,c),mul(s,s)),one),"unit");
 for(let q=1;q<=9;q++){
  const delta=F(q*q,100),t=sub(one,delta);
  for(let m=0;m<300;m++){
   // Deterministic nonuniform rational samples; centered around sqrt(delta) but deliberately include rejection.
   let P=Array.from({length:4},(_,i)=>mul(F(q,10),F(96+((m*(2*i+3)+i*i*7+k*11+q*13)%9),100)));
   const Q=P.map(p=>div(delta,p));
   const rays=dirs.map((v,i)=>[scale(P[i],v),scale(neg(Q[i]),v)]);
   panels++;
   let ok=true;
   for(let i=0;i<4;i++)for(let j=i;j<4;j++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)if(cmp(add(one,dot(rays[i][a],rays[j][b])),t)<0)ok=false;
   if(!ok){reject++;continue}
   valid++;
   let feasible=[];
   for(let sign=0;sign<2;sign++){
    const a=rays[0][sign],b=rays[1][sign];
    const C=(u,v)=>add(one,dot(u,v));
    let eligible=0;
    for(let u=-1;u<=1;u++)for(let v=-1;v<=1;v++){
     const pts=[a,b];if(u>=0)pts.push(rays[2][u]);if(v>=0)pts.push(rays[3][v]);
     const containsOrigin=pts.every(x=>pts.some(y=>cmp(cross(x,y),zero)<0));
     signCases++;if(containsOrigin){balanced++;eligible++;check(u===1-sign&&v===sign,"unique balancing signs")}
    }
    check(eligible===1,"unique balance");
    const cc=rays[2][1-sign],d=rays[3][sign];
    check(eq(dot(a,cc),zero)&&eq(dot(b,d),zero),"orthogonal partners");
    check(cmp(dot(a,b),zero)>0&&cmp(dot(a,d),zero)<0&&cmp(dot(b,cc),zero)<0&&cmp(dot(cc,d),zero)<0,"required sign");
    const hb=div(C(a,b),t);
    let any=false;
    for(const hc of [t,div(one,t)])for(const hd of [mul(hb,t),div(hb,t)]){
      const h=[one,hb,hc,hd],w=[a,b,cc,d];gaugeCases++;
      if(!w.every((x,i)=>w.every((y,j)=>i===j||eq(div(C(x,y),t),gain(h[i],h[j])))))continue;
      any=true;
      check(eq(hc,div(one,t))&&eq(hd,mul(hb,t)),"unique gauge");
      check(eq(mul(C(a,b),C(cc,d)),one),"forced reciprocal C");
    }
    feasible.push(any);
   }
   const x=mul(mul(P[0],P[1]),c),xp=mul(mul(Q[0],Q[1]),c),y=mul(mul(Q[2],P[3]),c),yp=mul(mul(P[2],Q[3]),c);
   check(eq(mul(x,xp),mul(y,yp)),"opposite products");
   oppositeProductChecks++;
   if(feasible.some(Boolean))oneFeasible++;
   if(feasible.every(Boolean))bothFeasible++;
   check(!feasible.every(Boolean),"both true atom candidates impossible");
  }
 }
}
console.log(JSON.stringify({panels,valid,reject,signCases,balanced,gaugeCases,oppositeProductChecks,oneFeasible,bothFeasible}));

})();

// Panel broad
(()=>{
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b===0n?abs(a):gcd(b,a%b);
const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d};const g=gcd(n,d);return [n/g,d/g]};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>F(-a[0],a[1]), sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]), div=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
const cmp=(a,b)=>{let v=a[0]*b[1]-b[0]*a[1];return v>0n?1:v<0n?-1:0};
const eq=(a,b)=>cmp(a,b)===0, zero=F(0), one=F(1);
const scale=(a,u)=>u.map(x=>mul(a,x)), dot=(u,v)=>add(mul(u[0],v[0]),mul(u[1],v[1])), cross=(u,v)=>sub(mul(u[0],v[1]),mul(u[1],v[0]));
function check(x,m){if(!x)throw Error(m)}
const gain=(a,b)=>cmp(a,b)>=0?div(a,b):div(b,a);
let panels=0,valid=0,reject=0,signCases=0,balanced=0,gaugeCases=0,oppositeProductChecks=0,oneFeasible=0,bothFeasible=0;
for(let k=2;k<=9;k++){
 const c=F(k*k-1,k*k+1),s=F(2*k,k*k+1),dirs=[[one,zero],[c,s],[zero,one],[neg(s),c]];
 check(eq(add(mul(c,c),mul(s,s)),one),"unit");
 for(let q=1;q<=9;q++){
  const t=F(q,10),delta=sub(one,t);
  for(let m=0;m<300;m++){
   // Deterministic nonuniform rational samples; centered around sqrt(delta) but deliberately include rejection.
   let P=Array.from({length:4},(_,i)=>F(1+((m*(2*i+3)+i*i*7+k*11+q*13)%19),10+((m*(i+5)+q+i*3)%17)));
   const Q=P.map(p=>div(delta,p));
   const rays=dirs.map((v,i)=>[scale(P[i],v),scale(neg(Q[i]),v)]);
   panels++;
   let ok=true;
   for(let i=0;i<4;i++)for(let j=i;j<4;j++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)if(cmp(add(one,dot(rays[i][a],rays[j][b])),t)<0)ok=false;
   if(!ok){reject++;continue}
   valid++;
   let feasible=[];
   for(let sign=0;sign<2;sign++){
    const a=rays[0][sign],b=rays[1][sign];
    const C=(u,v)=>add(one,dot(u,v));
    let eligible=0;
    for(let u=-1;u<=1;u++)for(let v=-1;v<=1;v++){
     const pts=[a,b];if(u>=0)pts.push(rays[2][u]);if(v>=0)pts.push(rays[3][v]);
     const containsOrigin=pts.every(x=>pts.some(y=>cmp(cross(x,y),zero)<0));
     signCases++;if(containsOrigin){balanced++;eligible++;check(u===1-sign&&v===sign,"unique balancing signs")}
    }
    check(eligible===1,"unique balance");
    const cc=rays[2][1-sign],d=rays[3][sign];
    check(eq(dot(a,cc),zero)&&eq(dot(b,d),zero),"orthogonal partners");
    check(cmp(dot(a,b),zero)>0&&cmp(dot(a,d),zero)<0&&cmp(dot(b,cc),zero)<0&&cmp(dot(cc,d),zero)<0,"required sign");
    const hb=div(C(a,b),t);
    let any=false;
    for(const hc of [t,div(one,t)])for(const hd of [mul(hb,t),div(hb,t)]){
      const h=[one,hb,hc,hd],w=[a,b,cc,d];gaugeCases++;
      if(!w.every((x,i)=>w.every((y,j)=>i===j||eq(div(C(x,y),t),gain(h[i],h[j])))))continue;
      any=true;
      check(eq(hc,div(one,t))&&eq(hd,mul(hb,t)),"unique gauge");
      check(eq(mul(C(a,b),C(cc,d)),one),"forced reciprocal C");
    }
    feasible.push(any);
   }
   const x=mul(mul(P[0],P[1]),c),xp=mul(mul(Q[0],Q[1]),c),y=mul(mul(Q[2],P[3]),c),yp=mul(mul(P[2],Q[3]),c);
   check(eq(mul(x,xp),mul(y,yp)),"opposite products");
   oppositeProductChecks++;
   if(feasible.some(Boolean))oneFeasible++;
   if(feasible.every(Boolean))bothFeasible++;
   check(!feasible.every(Boolean),"both true atom candidates impossible");
  }
 }
}
console.log(JSON.stringify({panels,valid,reject,signCases,balanced,gaugeCases,oppositeProductChecks,oneFeasible,bothFeasible}));

})();

// Panel constructed single contact
(()=>{
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b===0n?abs(a):gcd(b,a%b);
const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d};const g=gcd(n,d);return [n/g,d/g]};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>F(-a[0],a[1]), sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]), div=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
const cmp=(a,b)=>{let v=a[0]*b[1]-b[0]*a[1];return v>0n?1:v<0n?-1:0};
const eq=(a,b)=>cmp(a,b)===0, zero=F(0), one=F(1);
const scale=(a,u)=>u.map(x=>mul(a,x)), dot=(u,v)=>add(mul(u[0],v[0]),mul(u[1],v[1])), cross=(u,v)=>sub(mul(u[0],v[1]),mul(u[1],v[0]));
function check(x,m){if(!x)throw Error(m)}
const gain=(a,b)=>cmp(a,b)>=0?div(a,b):div(b,a);

let panels=0,valid=0,exactOneContact=0,oppositeGaugeCandidates=0;
for(let k=2;k<15;k++)for(let m=1;m<50;m++){
 const c=F(k*k-1,k*k+1),s=F(2*k,k*k+1),r=F(100+m,100),
       x=sub(mul(r,r),one),a=div(mul(x,s),mul(c,r)),
       t=div(sub(one,a),add(one,x)),delta=sub(one,t);
 if(cmp(t,zero)<=0||cmp(t,one)>=0)continue;
 for(let p=1;p<=30;p++){
  const PA=F(p,20), PB=div(x,mul(c,PA)), PD=div(a,mul(s,PA)), QC=div(a,mul(s,PB));
  const P=[PA,PB,div(delta,QC),PD],Q=P.map(p=>div(delta,p));
  const dirs=[[one,zero],[c,s],[zero,one],[neg(s),c]],rays=dirs.map((v,i)=>[scale(P[i],v),scale(neg(Q[i]),v)]);
  panels++;let ok=true;
  for(let i=0;i<4;i++)for(let j=i;j<4;j++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)if(cmp(add(one,dot(rays[i][a],rays[j][b])),t)<0)ok=false;
  if(!ok)continue;
  valid++;
  const C=(u,v)=>add(one,dot(u,v));
  const w=[rays[0][0],rays[1][0],rays[2][1],rays[3][0]];
  const h=[one,div(C(w[0],w[1]),t),div(one,t),C(w[0],w[1])];
  check(w.every((x,i)=>w.every((y,j)=>i===j||eq(div(C(x,y),t),gain(h[i],h[j])))),"constructed all six true gauges");
  // Exact positive balance: choose products zA=zB=1 and solve for zD,zC.
  const zD=div(add(w[0][0],w[1][0]),neg(w[3][0]));
  const zC=div(add(w[1][1],mul(zD,w[3][1])),neg(w[2][1]));
  check(cmp(zD,zero)>0&&cmp(zC,zero)>0,"positive products");
  for(let u=0;u<2;u++)check(eq(add(add(w[0][u],w[1][u]),add(mul(zC,w[2][u]),mul(zD,w[3][u]))),zero),"exact balance");
  exactOneContact++;
  const v=[rays[0][1],rays[1][1],rays[2][0],rays[3][1]];
  const hb=div(C(v[0],v[1]),t);
  for(const hc of [t,div(one,t)])for(const hd of [mul(hb,t),div(hb,t)]){
     const gh=[one,hb,hc,hd];oppositeGaugeCandidates++;
     check(!v.every((x,i)=>v.every((y,j)=>i===j||eq(div(C(x,y),t),gain(gh[i],gh[j])))),"opposite impossible");
  }
 }
}
console.log(JSON.stringify({panels,valid,exactOneContact,oppositeGaugeCandidates}));

})();
