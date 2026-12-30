"use strict";
// Exact rational 2x2 PSD order-interval and order-five rank-four splitting controls.
const ar=(n,f)=>Array.from({length:n},(_,i)=>f(i)), assert=(p,m)=>{if(!p)throw Error(m)};
const mat=(n,m)=>ar(n,()=>ar(m,()=>0n)),tr=A=>ar(A[0].length,i=>A.map(r=>r[i])),mul=(A,B)=>ar(A.length,i=>ar(B[0].length,j=>A[i].reduce((s,x,k)=>s+x*B[k][j],0n)));
const add=(A,B,s=1n)=>A.map((r,i)=>r.map((x,j)=>x+s*B[i][j])),sc=(A,s)=>A.map(r=>r.map(x=>x*s));
const eq=(A,B)=>A.every((r,i)=>r.every((x,j)=>x===B[i][j])),outer=(v,w=v)=>v.map(x=>w.map(y=>x*y));
const det=A=>{if(!A.length)return 1n;return A[0].reduce((s,x,j)=>s+x*(-1n)**BigInt(j)*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n);};
const psd2=A=>A[0][0]>=0n&&A[1][1]>=0n&&det(A)>=0n;
const adj2=A=>[[A[1][1],-A[0][1]],[-A[1][0],A[0][0]]], trace=A=>A.reduce((s,r,i)=>s+r[i],0n), block=(A,I,J=I)=>I.map(i=>J.map(j=>A[i][j]));
let ctr={rank4ZeroMatrices:0,splitIdentities:0,psdIntervalChecks:0,stationaryPanels:0,detIdentities:0};
for(let l of [[1n,1n,-1n,-1n,-1n],[1n,1n,-1n,-1n,0n],[1n,-1n,-1n,-1n,-1n],[1n,-1n,0n,0n,0n]])for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
 let k=ar(5,x=>x).find(x=>x!==i&&x!==j&&l[x]!==0n);if(k===undefined)continue;
 let I=[i,...ar(5,x=>x).filter(x=>x!==i&&x!==j&&x!==k),j],S=ar(5,r=>I.map(c=>r===c?1n:r===k?-l[c]/l[k]:0n));
 let rays=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)if(l[a]*l[b]===-1n)rays.push(ar(5,x=>BigInt(x===a||x===b)));for(let a=0;a<5;a++)if(l[a]===0n)rays.push(ar(5,x=>BigInt(x===a)));
 rays=rays.filter(x=>x[i]*x[j]===0n);let factors=[...rays];
 for(let a=0;a<rays.length;a++)for(let b=a+1;b<rays.length;b++){let x=rays[a].map((v,r)=>v+2n*rays[b][r]);if(!x[i]||!x[j])factors.push(x);}
 for(let seed=0;seed<5;seed++){
  let A1=mat(5,5), A2=mat(5,5);
  factors.forEach((x,r)=>{let o=sc(outer(x),BigInt(1+(r*7+seed*3)%9));if(x[j]===0n&&(x[i]!==0n||(r+seed)%2===0))A1=add(A1,o);else A2=add(A2,o);});
  let A=add(A1,A2),G=block(A,I),G1=block(A1,I),G2=block(A2,I);if(A[i][i]<=0n||A[j][j]<=0n||det(G)===0n)continue;
  assert(det(G)>0n&&A[i][j]===0n&&mul(A,l.map(x=>[x])).every(r=>r[0]===0n),"actual zero-entry rank-four");
  assert(eq(mul(mul(S,G1),tr(S)),A1)&&eq(mul(mul(S,G2),tr(S)),A2),"adapted congruence");ctr.splitIdentities+=2;
  let a=G[0][0],b=G[3][3],u=G[0].slice(1,3),v=G[3].slice(1,3),R=block(G,[1,2]),X=block(G1,[1,2]),den=a*b;
  assert(a>0n&&b>0n&&G[0][3]===0n,"exclusive coordinates");
  let U=add(add(sc(R,den),sc(outer(u),b),-1n),sc(outer(v),a),-1n),Y=add(sc(X,den),sc(outer(u),b),-1n);
  assert(U[0][0]>0n&&det(U)>0n&&psd2(Y)&&psd2(add(U,Y,-1n)),"exact Schur interval");ctr.psdIntervalChecks++;
  // Reconstruct both original rational lifted matrices using overlap/outer blocks.
  let Xd=add(Y,sc(outer(u),b));assert(eq(Xd,sc(X,den)),"exact overlap reconstruction");
  let B=mat(4,4);B[0][0]=a*den;for(let t=0;t<2;t++){B[0][t+1]=B[t+1][0]=den*u[t];for(let z=0;z<2;z++)B[t+1][z+1]=Xd[t][z];}
  assert(eq(B,sc(G1,den))&&eq(add(sc(G,den),B,-1n),sc(G2,den)),"both rational splits");ctr.splitIdentities+=2;ctr.rank4ZeroMatrices++;
  assert(A1.every(r=>r[j]===0n)&&A2.every(r=>r[i]===0n),"actual order-four supports");
 }
}
for(let a=1n;a<=5n;a++)for(let b=-3n;b<=3n;b++){
 let v=[a,b],w=[-b,a],Y=outer(v),Z=outer(w),U=add(Y,Z),D=add(outer(v,w),outer(w,v));
 assert(trace(mul(adj2(U),Y))===det(U),"rational trace equality");
 for(let s=-3n;s<=3n;s++)for(let t=-3n;t<=3n;t++){
  let X=add(sc(Y,1n+s),D,t);
  assert(det(X)===-t*t*(a*a+b*b)**2n,"stationary rank-one quadratic");ctr.detIdentities++;
  let P=add(Y,D,t);
  assert(trace(mul(adj2(U),P))===det(U)&&det(add(U,P,-1n))===det(P),"paired rank-one determinant equality");ctr.detIdentities++;
 }
 ctr.stationaryPanels++;
}
console.log(JSON.stringify(ctr));
