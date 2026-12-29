// Part I. Reciprocal antipodal axis-nullity obstruction
(()=>{
"use strict";
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>Q(-x[0],x[1]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),div=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],le=(x,y)=>x[0]*y[1]<=y[0]*x[1],sum=xs=>xs.reduce(add,Q(0)),sq=x=>mul(x,x),sgn=x=>x[0]<0n?-1:x[0]>0n?1:0,abs=x=>x[0]<0n?neg(x):x;
const dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i]))),scale=(a,s)=>a.map(x=>mul(x,s)),vsum=(xs,r)=>Array.from({length:r},(_,i)=>sum(xs.map(x=>x[i])));
function ck(x,m){if(!x)throw Error(m)}
let seed=918273;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
const delta=Q(1,100),t=sub(Q(1),delta);
let count={panels:0,validPanels:0,rejectedFloorPanels:0,dependent:0,independent:0,antipodalProducts:0,crossDots:0,pairedGaugeControls:0,nonorthogonalPairs:0,forbiddenStrict:0,productTests:0,oneDependencyOutside:0,residualPatterns:0,balancedResiduals:0,forbiddenResidualChecks:0,negativeProjectorCells:0};
function panel(r,tilt,c,asym){
 const basis=Array.from({length:r},(_,i)=>Array.from({length:r},(_,j)=>Q(i===j?1:0)));
 if(tilt)basis[1]=[Q(3,5),Q(4,5),...Array(r-2).fill(Q(0))];
 const dep=!!c,dirs=basis.slice();
 if(dep)dirs.push(vsum(basis.map((b,i)=>scale(b,c[i])),r));
 let m=dirs.length,amp=dirs.map((_,i)=>asym?Q(10+rand(3),100):Q(1,10));
 let v=dirs.map((u,i)=>[scale(u,amp[i]),scale(u,neg(div(delta,amp[i])))]);
 count.panels++;
 for(let u of dirs)ck(eq(dot(u,u),Q(1)),"unit direction");
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)ck(!eq(sq(dot(dirs[i],dirs[j])),Q(1)),"distinct axes");
 for(let i=0;i<m;i++){ck(eq(dot(v[i][0],v[i][1]),neg(delta)),"reciprocal antipodal");count.antipodalProducts++}
 // Literal all-pair C>=t screening; geometry only, not claimed physical.
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let a=0;a<2;a++)for(let b=0;b<2;b++){
  count.crossDots++;
  if(!le(neg(delta),dot(v[i][a],v[j][b]))){count.rejectedFloorPanels++;return;}
 }
 count.validPanels++;if(dep)count.dependent++;else count.independent++;
 const d=dep?c.map(neg).concat([Q(1)]):Array(m).fill(Q(0));
 const forbidden=[];
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let b=0;b<2;b++){
   // If two opposite labels share gauge, equality of C to third iff orthogonal.
   ck(eq(dot(v[i][0],v[j][b]),dot(v[i][1],v[j][b]))===eq(dot(dirs[i],v[j][b]),Q(0)),"paired-gauge orthogonality");count.pairedGaugeControls++;
 }
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let u=dot(dirs[i],dirs[j]);if(!sgn(u))continue;count.nonorthogonalPairs++;
  let a,b;
  if(dep&&sgn(d[i])&&sgn(d[j])){
    // Forbidden orientation pair relative to the sole dependency.
    let b0=sgn(d[i])===sgn(d[j])?1:0,b1=1-b0;
    let d0=dot(v[i][0],v[j][b0]),d1=dot(v[i][1],v[j][b1]);
    ck(eq(mul(abs(d0),abs(d1)),mul(sq(delta),sq(u))),"opposite forbidden product");
    ck(le(mul(abs(d0),abs(d1)),sq(delta))&&!eq(mul(abs(d0),abs(d1)),sq(delta)),"strict distinct cosine");count.productTests++;
    if(!eq(d0,neg(delta))){a=0;b=b0}else{a=1;b=b1}
    ck((a===b?1:-1)!==sgn(d[i])*sgn(d[j]),"forbidden sign parity");
  }else{a=0;b=sgn(u)>0?0:1;if(dep)count.oneDependencyOutside++}
  ck(!le(dot(v[i][a],v[j][b]),neg(delta)),"forced strict pair");
  forbidden.push([i,j,a+1,b+1]);count.forbiddenStrict++;
 }
 // Independent literal residual enumeration: state 0 absent,1 positive,2 negative.
 // The first r axes form an invertible basis; the extra coefficient (if any)
 // is fixed to one, solving each basis coefficient and then summing actual vectors.
 if(r<=5){
  for(let mask=1;mask<3**m;mask++){
    let z=mask,S=Array.from({length:m},()=>0).map(()=>{let a=z%3;z=(z-a)/3;return a});
    count.residualPatterns++;
    if(!dep||!S[r])continue;
    let aExtra=S[r]===1?amp[r]:neg(div(delta,amp[r])),coeff=[v[r][S[r]-1]],ok=true;
    for(let i=0;i<r;i++){
      let need=neg(mul(aExtra,c[i]));
      if(!S[i]){if(sgn(need))ok=false;continue}
      let aBasis=S[i]===1?amp[i]:neg(div(delta,amp[i])),w=div(need,aBasis);
      if(sgn(w)<=0)ok=false;else coeff.push(scale(v[i][S[i]-1],w));
    }
    if(!ok)continue;
    ck(vsum(coeff,r).every(x=>eq(x,Q(0))),"literal residual balance");
    for(let [i,j,a,b] of forbidden){ck(!(S[i]===a&&S[j]===b),"no forbidden pair in balanced residual");count.forbiddenResidualChecks++}
    count.balancedResiduals++;
  }
 }
}
for(let r=2;r<=8;r++)for(let tr=0;tr<25;tr++)for(let tilt of [false,true]){
 // extra axis in orthonormal subset (never both tilted basis members).
 let pool=Array.from({length:r},(_,i)=>i).filter(i=>!tilt||i!==0);
 if(pool.length<2){panel(r,tilt,null,false);continue}
 let h=2+rand(pool.length-1),out=pool.slice(0,h),pp=out.slice(1).map(()=>Q(1+rand(3),10)),ss=sum(pp.map(sq)),den=add(Q(1),ss),cc=Array(r).fill(Q(0));cc[out[0]]=div(sub(Q(1),ss),den);
 for(let i=1;i<h;i++)cc[out[i]]=div(mul(Q(rand(2)?2:-2),pp[i-1]),den);
 if(!sgn(cc[out[0]]))continue;
 panel(r,tilt,cc,false);panel(r,tilt,cc,true);
 panel(r,tilt,null,false);
}
// Independent asymmetric 2-axis and 3-axis planar panels with rational unit
// directions; choose reciprocal magnitudes near one, reject C<t exact.
// The following extra-axis controls are represented by unit plane vectors.
for(let i=1;i<=8;i++)for(let j=1;j<=8;j++){
 let a=Q(i,10),b=Q(j,10);if(eq(a,b))continue;
 // Here orthonormal basis + extra; nonorthogonal axes among these 3.
 let cc=[div(sub(Q(1),sq(a)),add(Q(1),sq(a))),div(mul(Q(j%2?2:-2),a),add(Q(1),sq(a)))];
 panel(2,false,cc,true);
}
// Geometric negative projector at nine labels (NOT asserted physical).
const U=[[Q(1),Q(0)],[Q(0),Q(1)],[Q(3,5),Q(4,5)],[Q(-4,5),Q(3,5)]];
const rows=U.flatMap(u=>[scale(u,Q(1,10)),scale(u,Q(-1,10))]).concat([[Q(0),Q(0)]]);
const P=rows.map((u,i)=>rows.map((v,j)=>sub(Q(i===j?1:0),div(dot(u,v),mul(Q(4),delta)))));
for(let i=0;i<rows.length;i++)for(let j=0;j<rows.length;j++){
 ck(le(neg(delta),dot(rows[i],rows[j])),"geometric C floor");
 ck(eq(sum(P[i].map((p,k)=>mul(p,P[k][j]))),P[i][j]),"projector idempotent");
 if(sgn(P[i][j])<0)count.negativeProjectorCells++;
}
ck(count.negativeProjectorCells>0,"negative projector nonempty");
console.log(JSON.stringify(count));

})();
// Part II. Extremal covariance and full-rank peeling
(()=>{
"use strict";
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("zero");let g=gcd(a,b);return [a/g,b/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>Q(-x[0],x[1]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),div=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],le=(x,y)=>x[0]*y[1]<=y[0]*x[1],sum=xs=>xs.reduce(add,Q(0)),sq=x=>mul(x,x),sgn=x=>x[0]<0n?-1:x[0]>0n?1:0;
function ck(x,m){if(!x)throw Error(m)}
let seed=18273645;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
let count={actualPanels:0,actualFullNonzero:0,actualDeficientZero:0,actualRouteBounds:0,actualFactors:0,actualBalancedCells:0,actualCaps:0,actualCalibratedDual:0,peelingSteps:0,syntheticPanels:0,syntheticChecks:0,syntheticObstructions:0,sideAxisBalance:0,inequalityAbove:0,inequalityBelow:0,positiveFloorSlack:0};
const q_i=(n,k)=>n<k?n:k, cmp=(a,b)=>le(a,b)?(eq(a,b)?0:-1):1;
function checkExtreme(labels,G,L,k,t,o,U,side,actual){
 let W=labels.map(x=>div(x.pi,Q(x.n))),A=U.filter(i=>cmp(W[i],W[o])>0),B=U.filter(i=>cmp(W[i],W[o])<0),S=side===1?A:B;
 if(!S.length)return null;
 let j=S.reduce((j,i)=>side===1?(le(W[i],W[j])?i:j):(le(W[j],W[i])?i:j),S[0]),g=G[j][j],axis=labels[j].axis;
 // side-axis balance in literal scalar signed feature coordinates.
 for(let group of [A,B])for(let a of new Set(group.map(i=>labels[i].axis))){
  let ids=group.filter(i=>labels[i].axis===a);
  let v=sum(ids.map(i=>mul(group===A?Q(labels[i].n):labels[i].pi,labels[i].signed)));
  ck(eq(v,Q(0)),"side-axis weighted balance");count.sideAxisBalance++;
 }
 let ownWeight=side===1?Q(labels[j].n):labels[j].pi, sameWeight=sum(S.filter(i=>labels[i].axis===axis&&sgn(labels[i].signed)===sgn(labels[j].signed)).map(i=>side===1?Q(labels[i].n):labels[i].pi));
 let delta=sub(Q(1),t),d=Q(q_i(labels[j].n,k),k);
 let term1=mul(sub(sameWeight,ownWeight),mul(g,add(g,delta)));
 let term2=sum(S.filter(i=>labels[i].axis!==axis).map(i=>mul(side===1?Q(labels[i].n):labels[i].pi,sq(G[i][j]))));
 let other=side===1?B:A,term3=sum(other.map(i=>mul(side===1?labels[i].pi:Q(labels[i].n),sq(G[i][j]))));
 term3=mul(term3,side===1?div(Q(1),W[j]):W[j]);
 let lhs=sum([term1,term2,term3]),rhs=mul(mul(ownWeight,g),mul(t,sub(Q(1),d)));
 ck(le(Q(0),term1)&&le(Q(0),term2)&&le(Q(0),term3),"nonnegative covariance components");
 let denom=side===1?mul(Q(k),labels[j].pi):Q(k*labels[j].n),scaled=mul(div(t,denom),sum(U.map(i=>mul(G[i][j],L[i][j]))));
 // Independently compute literal sum of baseline errors for all distinct i.
 let err=Q(0);
 for(let i of U)if(i!==j){
  let C=add(Q(1),G[i][j]),base=mul(div(C,t),cmp(W[i],W[j])>=0?mul(Q(k*labels[i].n),labels[j].pi):mul(Q(k*labels[j].n),labels[i].pi));
  // Above/B and below/A comparison: W order exactly determines appropriate side baseline.
  let e=mul(G[i][j],sub(L[i][j],base));ck(le(Q(0),e),"actual >= baseline sign");
  if(eq(C,t)&&sgn(e)>0)count.positiveFloorSlack++;err=add(err,e);
  if(!eq(C,t))ck(eq(e,Q(0)),"strict route equality");
 }
 ck(eq(sub(scaled,sub(lhs,rhs)),mul(div(t,denom),err)),"exact covariance residual and floor slack");
 if(actual){ck(eq(scaled,Q(0))&&le(lhs,rhs),"actual balance and deficiency");if(eq(d,Q(1)))ck(eq(lhs,Q(0)),"full rank extremal peel");}
 else {count.syntheticChecks++;if(sgn(sub(lhs,rhs))>0){ck(sgn(scaled)>0,"nonphysical scalar");count.syntheticObstructions++}}
 if(side===1)count.inequalityAbove++;else count.inequalityBelow++;
 return {j,d,axis};
}
function actualPanel(r,k,oGroup,full){
 let m=r+1,groups=[],labels=[],pi=[],W=[],Bbase=BigInt(100*k);
 const delta=Q(1,10n**10n*BigInt(k*k*m*m)+1n),t=sub(Q(1),delta);
 for(let a=0;a<m;a++){
  let n=BigInt(a===oGroup?1+rand(k+2):full?k+rand(k+3):1+rand(2*k+1));W[a]=Q(1,Bbase**BigInt(2*a));pi[a]=mul(Q(n),W[a]);let axis=a===oGroup?-1:a;
  let size=axis<0?1:2,ids=[];
  for(let s=0;s<size;s++){ids.push(labels.length);labels.push({axis,group:a,n,pi:pi[a],signed:axis<0?Q(0):Q(s===0?1:-1)})}groups.push(ids)
 }
 const n=labels.length,o=groups[oGroup][0],K=BigInt(k);
 let G=labels.map(i=>labels.map(j=>i.axis>=0&&i.axis===j.axis?mul(delta,mul(i.signed,j.signed)):Q(0)));
 const C=G.map(row=>row.map(g=>add(Q(1),g)));
 const M=labels.map((i,a)=>labels.map((j,b)=>a===b?C[a][b]:i.group===j.group?t:i.group<j.group?div(Q(1),t):t));
 const H=groups.map((ids,a)=>groups.map((_,b)=>a===b?Q(q_i(labels[ids[0]].n,K),K):div(Q(1,Bbase**BigInt(Math.abs(a-b))),t)));
 let L=labels.map(()=>labels.map(()=>Q(0)));
 // normalized nonnegative row factor Gram via pair factors and positive singletons.
 for(let a=0;a<m;a++)for(let b=a;b<m;b++){
  let z=a===b?sub(H[a][a],sum(H[a].filter((_,i)=>i!==a))):H[a][b];ck(sgn(z)>0,"strict comparison residual");
  let ids=a===b?groups[a]:groups[a].concat(groups[b]);
  for(let i of ids)for(let j of ids){
   // B_i B_j = k n_i n_j /(Bbase^(group_i+group_j)).
   let bprod=Q(K*labels[i].n*labels[j].n,Bbase**BigInt(labels[i].group+labels[j].group));
   L[i][j]=add(L[i][j],mul(z,bprod));
   let gain=labels[i].group===labels[j].group?Q(1):labels[i].group<labels[j].group?div(Q(1),t):t;
   ck(eq(gain,div(M[i][j],C[i][j])),"literal true gauge");
  }count.actualFactors++;
 }
 let N=L.map((row,i)=>row.map((l,j)=>mul(l,div(C[i][j],M[i][j]))));
 let caps=Array(n).fill(Q(0)),ls=Q(0),ns=Q(0),cost=Q(0);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  let Kcost=i===j?labels[i].n*q_i(labels[i].n,K):K*labels[i].n,cap=mul(Q(Kcost),labels[j].pi);
  ck(le(N[i][j],cap),"physical moment cap");if(!eq(M[i][j],t))ck(eq(N[i][j],cap),"actual active equality");
  caps[j]=add(caps[j],mul(Q(Kcost),sub(M[i][j],t)));count.actualRouteBounds++;ls=add(ls,L[i][j]);ns=add(ns,N[i][j]);
 }
 for(let i=0;i<n;i++){
   ck(le(Q(0),caps[i])&&le(caps[i],Q(1)),"calibrated row caps");cost=add(cost,mul(caps[i],labels[i].pi));count.actualCaps++;
   for(let j=0;j<n;j++){ck(eq(sum(G[i].map((g,h)=>mul(g,L[h][j]))),Q(0)),"full geometric balance");count.actualBalancedCells++;}
 }
 ck(eq(ls,add(mul(t,ns),cost)),"calibrated exact tight dual");count.actualCalibratedDual++;
 let U=labels.map((v,i)=>v.axis>=0?i:-1).filter(i=>i>=0);
 while(U.length){
   let a=checkExtreme(labels,G,L,K,t,o,U,1,true),b=checkExtreme(labels,G,L,K,t,o,U,-1,true);
   let sel=a&&eq(a.d,Q(1))?a:b&&eq(b.d,Q(1))?b:null;
   if(!sel)break;
   U=U.filter(i=>labels[i].axis!==sel.axis);count.peelingSteps++;
 }
 if(full){ck(!U.length,"full nonzero complete peel");count.actualFullNonzero++}
 if(labels[o].n<K)count.actualDeficientZero++;
 count.actualPanels++;
}
for(let r=2;r<=7;r++)for(let k=2;k<=5;k++)for(let g=0;g<=r;g++)for(let full of [false,true])actualPanel(r,k,g,full);

// Synthetic no-lock moment arithmetic: actual row identities GL=0 NOT asserted.
// Exact reciprocal feature vectors on three nonorthogonal axes, duplicates per side allowed.
const axes=[[Q(1),Q(0)],[Q(0),Q(1)],[Q(3,5),Q(4,5)]];
for(let tr=0;tr<350;tr++){
 let k=BigInt(2+rand(5)),delta=Q(1,1000),t=sub(Q(1),delta),labels=[{axis:-1,n:1n,pi:Q(1),signed:Q(0)}],o=0;
 for(let a=0;a<3;a++)for(let side of [1,-1]){
  if(rand(3)===0)continue;
  let c=1+rand(2);for(let l=0;l<c;l++){
   if(side===1){
    let n=k+BigInt(rand(3)),j=labels.length;labels.push({axis:a,n,pi:Q(n*10n**BigInt(j+1)),signed:Q(1)});
    j=labels.length;labels.push({axis:a,n,pi:Q(n*10n**BigInt(j+1)),signed:Q(-1)});
   }else{
    let p=Q(1,10n**BigInt(labels.length+1)),n=k+BigInt(rand(3));labels.push({axis:a,n,pi:p,signed:Q(1)});
    labels.push({axis:a,n:n+1n,pi:p,signed:Q(-1)});
   }
  }
 }
 let n=labels.length,W=labels.map(i=>div(i.pi,Q(i.n))),G=labels.map(i=>labels.map(j=>i.axis<0||j.axis<0?Q(0):mul(mul(delta,mul(i.signed,j.signed)),sum(axes[i.axis].map((x,k)=>mul(x,axes[j.axis][k]))))));
 let L=labels.map((i,a)=>labels.map((j,b)=>{
  if(a===b)return mul(Q(i.n*q_i(i.n,k)),i.pi);
  let C=add(Q(1),G[a][b]),upper=cmp(W[a],W[b])>=0?mul(Q(k*i.n),j.pi):mul(Q(k*j.n),i.pi);
  return eq(C,t)?mul(upper,Q(1,2)):mul(upper,div(C,t));
 }));
 let U=labels.map((v,i)=>v.axis>=0?i:-1).filter(i=>i>=0);
 checkExtreme(labels,G,L,k,t,o,U,1,false);checkExtreme(labels,G,L,k,t,o,U,-1,false);count.syntheticPanels++;
}
console.log(JSON.stringify(count));

})();
