'use strict';
const assert=b=>{if(!b)throw Error('assertion')}, abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},lcm=(a,b)=>abs(a*b)/gcd(a,b);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),sc=(a,t)=>a.map(x=>x*t),add=(a,b)=>a.map((x,i)=>x+b[i]),sum=a=>a.reduce(add,Array(9).fill(0n));
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const P=n=>n.flatMap(a=>n.map(b=>a*b));
const mat=x=>[x.slice(0,3),x.slice(3,6),x.slice(6)];
const det=m=>m.length===0?1n:m.reduce((s,r,i)=>s+(i%2?-1n:1n)*r[0]*det(m.filter((_,j)=>i!==j).map(x=>x.slice(1))),0n);
const sub=(A,I)=>I.map(i=>I.map(j=>A[i][j]));
let count={generic:0,maximizers:0,planar:0,rows:0,formula:0,groupPSD:0,derivative:0,quadratic:0,overlap:0};
function lap(n,weights){
 let G=Array.from({length:n},()=>Array(n).fill(0n)),q=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let h=weights[q++];G[i][i]+=h;G[j][j]+=h;G[i][j]=G[j][i]=-h;}return G;
}
const matching=[[0,1,2,3],[0,2,1,3],[0,3,1,2]];
for(let code=0;code<4**6;code++){
 let t=code,w=[];for(let j=0;j<6;j++){w.push(BigInt(t%4+1));t=Math.floor(t/4)}
 const G=lap(4,w),L=G.flat().reduce(lcm,1n),C=G.map(row=>row.map(x=>-L/x));count.generic++;
 const prod=matching.map(([i,j,k,l])=>G[i][j]*G[k][l]);let max=prod.reduce((a,b)=>a>b?a:b);
 for(let q=0;q<3;q++)if(prod[q]===max){
  const [i,j,k,l]=matching[q],h=-G[i][j],p=-G[k][l],a=-G[i][k],b=-G[i][l],c=-G[j][k],d=-G[j][l];
  const beta=G[k].map((x,r)=>x*G[l][r]),u=C.map(r=>dot(r,beta)),v=dot(beta,u);
  assert(u[k]===0n&&u[l]===0n);count.rows+=2;
  const expected=2n*a*b*c*d*(L/h)-p*(G[k][k]*(b+d)+G[l][l]*(a+c))*L-(a*b)**2n*(L/G[i][i])-(c*d)**2n*(L/G[j][j]);
  assert(v===expected&&v<0n);count.formula++;
  assert(h*p>=a*d&&h*p>=b*c&&2n*a*b*c*d<2n*h*p*(a+c)*(b+d));count.maximizers++;
 }
}
for(let code=0;code<4**3;code++){
 let t=code,w=[];for(let j=0;j<3;j++){w.push(BigInt(t%4+1));t=Math.floor(t/4)}
 const G=lap(3,w),L=G.flat().reduce(lcm,1n),C=G.map(row=>row.map(x=>-L/x));
 for(let i=0;i<3;i++){
  const [k,l]=[0,1,2].filter(j=>i!==j),p=-G[k][l],a=-G[i][k],b=-G[i][l];
  const beta=G[k].map((x,r)=>x*G[l][r]),u=C.map(r=>dot(r,beta)),v=dot(beta,u);
  assert(u[k]===0n&&u[l]===0n);count.rows+=2;
  assert(v===-p*(G[k][k]*b+G[l][l]*a)*L-(a*b)**2n*(L/G[i][i])&&v<0n);count.planar++;
 }
}
function rankPSD(x,n){
 const A=mat(x);assert(A.every(r=>dot(r,n)===0n));
 const d=[A[0][0],A[1][1],A[2][2],...[[0,1],[0,2],[1,2]].map(I=>det(sub(A,I))),det(A)];
 return d.every(x=>x>=0n)&&d.slice(3,6).some(x=>x>0n)&&d[6]===0n;
}
function literal(N,C,partition){
 const A=C.map(r=>sum(r.map((v,j)=>sc(P(N[j]),v)))),Q=N.map(P),[i,j,k,l]=partition;
 const Z=P(cross(N[i],N[j])),phi=x=>N[k].reduce((s,v,u)=>s+v*dot(mat(x)[u],N[l]),0n);
 let labels=[],weights=[],groups=[];
 A.forEach((x,g)=>{
  // three rank-two labels per group, at least two independent directions
  const u=cross(N[g],[1n,0n,0n]),v=u.every(x=>x===0n)?cross(N[g],[0n,1n,0n]):u;
  const w=cross(N[g],v),U=P(v),V=P(w);
  let L=10000n;
  const xs=[add(sc(x,L),sc(U,3n)),add(sc(x,L),sc(V,3n)),add(sc(x,L),sc(add(U,V),-2n))],ws=[2n,2n,3n];
  assert(sum(xs.map((z,r)=>sc(z,ws[r]))).every((z,m)=>z===7n*L*x[m]));
  assert(xs[0].some((a,i)=>xs[0].some((b,j)=>a*xs[1][j]!==b*xs[1][i])));
  for(let r=0;r<3;r++){assert(rankPSD(xs[r],N[g]));count.groupPSD++;labels.push(xs[r]);weights.push(ws[r]);groups.push(g)}
 });
 // At least two independent directions per group, hence sum of dimensions ≥8>6.
 assert(A.length*2>6);count.overlap++;
 const delta=labels.map(x=>sc(Z,phi(x)));
 let first=0n,second=0n;
 for(let r=0;r<labels.length;r++){
  const g=groups[r];assert(mat(delta[r]).every(row=>dot(row,N[g])===0n));
  first+=weights[r]*dot(Q[g],delta[r]);second+=weights[r]*dot(sc(Z,phi(Q[g])),delta[r]);
 }
 assert(first===0n);count.derivative++;
 assert(second<0n);count.quadratic++;
 let L=1n;while(!labels.every((x,r)=>rankPSD(add(sc(x,L),delta[r]),N[groups[r]])&&rankPSD(add(sc(x,L),sc(delta[r],-1n)),N[groups[r]])))L*=2n;
 count.groupPSD+=2*labels.length;
 // Exact weighted stress quadratic computed on full ambient tensor, no inverse.
 let q=0n;for(let g=0;g<4;g++)for(let h=0;h<4;h++)q+=C[g][h]*phi(Q[g])*phi(Q[h]);
 assert(second===7n*10000n*q*dot(Z,Z));count.quadratic++;
}
const T=[[1n,1n,1n],[1n,-1n,-1n],[-1n,1n,-1n],[-1n,-1n,1n]];
literal(T,T.map((_,i)=>T.map((_,j)=>i===j?-1n:3n)),[0,1,2,3]);
literal([[1n,0n,0n],[-1n,2n,0n],[-1n,-2n,0n],[0n,0n,1n]],[[-60n,30n,30n,1n],[30n,-3n,5n,2n],[30n,5n,-3n,3n],[1n,2n,3n,0n]],[2,3,0,1]);
console.log('PASS',count);
