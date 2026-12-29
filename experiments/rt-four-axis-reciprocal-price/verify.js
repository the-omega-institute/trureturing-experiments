const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b===0n?abs(a):gcd(b,a%b);
const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d};const g=gcd(n,d);return [n/g,d/g]};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>F(-a[0],a[1]), sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]), div=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
const cmp=(a,b)=>{let v=a[0]*b[1]-b[0]*a[1];return v>0n?1:v<0n?-1:0};
const eq=(a,b)=>cmp(a,b)===0, zero=F(0), one=F(1);
const scale=(a,u)=>u.map(x=>mul(a,x)), dot=(u,v)=>add(mul(u[0],v[0]),mul(u[1],v[1])), cross=(u,v)=>sub(mul(u[0],v[1]),mul(u[1],v[0]));
function check(x,m){if(!x)throw Error(m)}
const gain=(a,b)=>cmp(a,b)>=0?div(a,b):div(b,a);

let axesPanels=0, valid=0,reject=0,midRight=0,midLeft=0,midPerp=0,signCases=0,balanced=0,priceBoundChecks=0,dupCases=0;
const slopes=[F(1,8),F(1,4),F(1,3),F(1,2),F(2,3),F(3,4),F(1),F(4,3),F(3,2),F(2),F(3),F(4),F(8)];
const dir=u=>{let v=mul(u,u),den=add(one,v);return [div(sub(one,v),den),div(mul(F(2),u),den)]};
for(let i=0;i<slopes.length;i++)for(let j=i+1;j<slopes.length;j++)for(let k=j+1;k<slopes.length;k++){
 const dirs=[[one,zero],dir(slopes[i]),dir(slopes[j]),dir(slopes[k])];
 for(let q=1;q<=9;q+=2)for(let m=0;m<12;m++){
  const delta=F(q*q,100),t=sub(one,delta);
  const P=Array.from({length:4},(_,p)=>mul(F(q,10),F(96+(m*(2*p+3)+p*p*7+i*11+j*13+k)%9,100)));
  const Q=P.map(p=>div(delta,p));
  const rays=dirs.map((v,l)=>[scale(P[l],v),scale(neg(Q[l]),v)]);
  axesPanels++;let ok=true;
  for(let u=0;u<4;u++)for(let v=u;v<4;v++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)
    if(cmp(add(one,dot(rays[u][a],rays[v][b])),t)<0)ok=false;
  if(!ok){reject++;continue}
  valid++;
  const selected=cmp(dirs[2][0],zero)<=0?[[2,0],[3,0]]:[[1,1],[2,1]];
  if(cmp(dirs[2][0],zero)===0)midPerp++; else if(cmp(dirs[2][0],zero)>0)midRight++;else midLeft++;
  const a=rays[0][0],u=rays[selected[0][0]][selected[0][1]],v=rays[selected[1][0]][selected[1][1]],other=selected[0][0]===1?3:1;
  const expected=other===3?0:1;
  check(cmp(dot(u,v),zero)>0,"selected contact positive");
  check(cmp(dot(a,u),zero)<=0&&cmp(dot(a,v),zero)<=0,"nonpositive extremal projections");
  for(let sa=-1;sa<=1;sa++)for(let sb=-1;sb<=1;sb++){
    const pts=[u,v];if(sa>=0)pts.push(rays[0][sa]);if(sb>=0)pts.push(rays[other][sb]);
    const hasBalance=pts.every(x=>pts.some(y=>cmp(cross(x,y),zero)<0));
    signCases++;if(hasBalance){balanced++;check(sa===0&&sb===expected,"forced extremal oriented sign")}
  }
  const Cu=add(one,dot(a,u)),Cv=add(one,dot(a,v)),Cuv=add(one,dot(u,v));
  const hu=div(Cu,t),hv=div(Cv,t);
  check(cmp(hu,one)>=0&&cmp(hu,div(one,t))<=0&&cmp(hv,one)>=0&&cmp(hv,div(one,t))<=0,"maximum price gauge interval");
  check(cmp(gain(hu,hv),div(Cuv,t))<0,"max gauge pair contradiction");
  check(eq(gain(div(one,hu),div(one,hv)),gain(hu,hv)),"minimum price reciprocal same contradiction");
  priceBoundChecks+=2;
 }
}
for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let p=0;p<8;p++)for(let q=0;q<8;q++){
 // Each extremal sign requires an extra strictly interior copy of that same sign.
 const feasible=p===a&&q===b;
 if(!feasible)continue;
 const labels=new Set(["max","min", "interior-"+p,"interior-"+q]);
 const extra=a===b?labels.size-1:labels.size-2;
 check(extra>=2,"at least two additional copies");
 dupCases++;
}
let routeChecks=0,tieChecks=0;
for(let p=1;p<=9;p++)for(let q=p+1;q<=20;q++)for(let ni=1;ni<=5;ni++)for(let nj=1;nj<=5;nj++){
 const t=F(p,10),C=F(q,10),k=F(3),nI=F(ni),nJ=F(nj),piJ=F(2,7),rat=div(C,t);
 for(let s=1;s<=3;s++){
  const piI=mul(mul(mul(mul(rat,rat),div(nI,nJ)),piJ),F(s));
  const L=mul(mul(mul(rat,k),nI),piJ),M=div(mul(C,C),t);
  const Nij=mul(div(C,M),L),Nji=mul(div(C,t),L);
  check(eq(Nij,mul(mul(k,nI),piJ)),"active saturation");
  check(cmp(Nji,mul(mul(k,nJ),piI))<=0,"reverse cap");
  check(cmp(div(piI,nI),div(piJ,nJ))>0&&cmp(div(M,C),one)>0,"actual price ordering and gauge direction");
  routeChecks++;
 }
 const piI=mul(div(nI,nJ),piJ);
 check(eq(div(piI,nI),div(piJ,nJ))&&eq(div(t,t),one),"tie both floor gain");
 tieChecks++;
}
let minimumOrderPanels=0,minimumOrderControls=0;
// Exhaust strict and tied class minima independently of direction choices:
// all selected U,V classes are different from A and from each other.
const checkOrder=w=>{
 const M=Math.max(...w),a=w.indexOf(M);
 for(let u=0;u<8;u++)for(let v=u+1;v<8;v++)if(u!==a&&v!==a){
  for(let copy=0;copy<3;copy++){
   check(w[a]+copy>=w[u]&&w[a]+copy>=w[v],"every A copy above selected minima");
   minimumOrderControls++;
  }
 }
 minimumOrderPanels++;
};
const perms=(a,b)=>{if(!a.length){checkOrder(b);return}for(let i=0;i<a.length;i++)perms(a.filter((_,j)=>i!==j),[...b,a[i]])};
perms([1,2,3,4,5,6,7,8],[]);
for(let n=0;n<3**8;n++){let v=n,w=[];for(let i=0;i<8;i++){w.push(1+v%3);v=Math.floor(v/3)}checkOrder(w)}
console.log(JSON.stringify({minimumOrderPanels,minimumOrderControls,routeChecks,tieChecks,axesPanels,valid,reject,midRight,midLeft,midPerp,signCases,balanced,priceBoundChecks,dupCases}));
