"use strict";
const assert=(b,s)=>{if(!b)throw Error(s)};
const A=[[0n,1n,0n],[0n,0n,1n],[1n,1n,1n]], B=[[-1n,-1n,1n],[1n,0n,0n],[0n,1n,0n]];
const I=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]];
const mul=(X,Y)=>X.map(r=>Y[0].map((_,j)=>r.reduce((s,x,i)=>s+x*Y[i][j],0n)));
const mv=(X,v)=>X.map(r=>r.reduce((s,x,i)=>s+x*v[i],0n));
const abs=x=>x<0n?-x:x, max=(x,y)=>x>y?x:y;
assert(JSON.stringify(mul(A,B).map(r=>r.map(String)))===JSON.stringify(I.map(r=>r.map(String))),"inverse");
let a=I,b=I, checks=0, maxRoundedErrorNum=0n, Ns=100000;
let depths=new Int16Array(Ns+1), counts=new Int32Array(Ns+1);
for(let k=0;k<=120;k++){
  let u=a[0], H=u[0]+u[1]+4n*u[2];
  if(k>=3){
    let s=u.reduce((x,y)=>x+y,0n), E2=max(abs(b[0][1]),max(abs(b[1][1]),abs(b[2][1])))+max(abs(b[0][2]),max(abs(b[1][2]),abs(b[2][2])));
    // E2 is twice the covering radius upper bound. Threshold E2*H ensures r > 2E.
    for(let delta of [1n,2n,3n,17n,1001n,10n**16n]){
      let n=E2*H+delta;
      let y=mv(a,[n,n,4n*n]);
      assert(y[0]===n*H,"target first coordinate");
      y=y.map((v,i)=>i===0?n:(2n*v+H)/(2n*H));
      let x=mv(b,y);
      assert(x.every(z=>z>0n)&&x[2]>x[0]+x[1],"rounded cone");
      let earlier=[x[2]-x[0]-x[1],x[0],x[1]];
      assert(mv(a,x)[0]===n&&mv(mul(a,A),earlier)[0]===n,"extend");
      for(let j=0;j<3;j++){let e=abs(H*x[j]-n*(j===2?4n:1n));assert(2n*e<=H*E2,"round bound");maxRoundedErrorNum=max(maxRoundedErrorNum,e);}
      checks++;
    }
    if(s<=BigInt(Ns)){
      let ways=new Int32Array(Ns+1-Number(s));ways[0]=1;
      for(let q of u.map(Number))for(let j=q;j<ways.length;j++)ways[j]+=ways[j-q];
      for(let j=0;j<ways.length;j++)if(ways[j]){depths[j+Number(s)]=k+1;counts[j+Number(s)]=ways[j];}
    }
  }
  a=mul(a,A);b=mul(b,B);
}
let maxCount=0, argmax=[];
for(let n=3;n<=Ns;n++){assert(depths[n]>=4&&counts[n]>=1,"finite n≥3");if(counts[n]>maxCount){maxCount=counts[n];argmax=[n]}else if(counts[n]===maxCount)argmax.push(n);}
assert(counts[3]===1&&counts[61]===9,"source examples");
console.log(JSON.stringify({exactRoundedExtensions:checks,enumeratedN:Ns-2,p61:counts[61],depth61:depths[61],maxCount,argmax:argmax.slice(0,15),argmaxCount:argmax.length,maxDepth:Math.max(...depths)}));
