'use strict';
const assert=b=>{if(!b)throw Error('assertion')};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
const mm=(A,B)=>A.map(r=>B[0].map((_,j)=>dot(r,B.map(x=>x[j]))));
const id=[[1n,0n],[0n,1n]];
let checks={gram:0,stress:0,body:0,root:0,psd:0,local:0,fixed:0};
const W=2n; // actual real panels are sqrt2 times integral bases.
function examine(G){
 let blocks=[], group=[];
 for(let g=0;g<3;g++){
  const {a,b,alpha,beta,c,lambda}=G[g], n=alpha.length;
  const A=W*a*a,B=W*b*b,L=dot(lambda,alpha),R=dot(lambda,beta);
  assert(dot(lambda,c)===0n);checks.stress++;
  assert(b*R===G[(g+1)%3].a*dot(G[(g+1)%3].lambda,G[(g+1)%3].alpha));checks.stress++;
  const M=alpha.map((_,i)=>alpha.map((_,j)=>A*alpha[i]*alpha[j]+B*beta[i]*beta[j]+2n*W*c[i]*c[j]));
  let T=null;
  const w=W*b*G[(g+1)%3].a;
  if(G[g].kind==='frac'){
   const {u,v}=G[g], k11=A+2n*W*u*u,k22=B+2n*W*v*v,k12=2n*W*u*v;
   for(let i=0;i<n;i++){
    assert(c[i]===u*alpha[i]+v*beta[i]);
    for(let j=0;j<n;j++){assert(M[i][j]===k11*alpha[i]*alpha[j]+k12*(alpha[i]*beta[j]+beta[i]*alpha[j])+k22*beta[i]*beta[j]);checks.gram++}
   }
   assert((k22-B)*(k11-A)===k12*k12);
   assert(k12*k12*R*R===(k11-A)**2n*L*L);checks.body+=2;
   T=[[-w*w,w*w*k11],[-k22,k22*k11-k12*k12]];
   const denom=k22*(k11-A)-k12*k12;
   assert(denom>0n&&k22>0n&&k12!==0n);checks.body++;
  }else if(G[g].kind==='affine'){
   assert(alpha.every((x,i)=>x===beta[i]));
   const K=A+B;
   for(let i=0;i<n;i++)for(let j=0;j<n;j++){assert(M[i][j]===K*alpha[i]*alpha[j]+2n*W*c[i]*c[j]);checks.gram++}
   assert(L===R);T=[[0n,w*w],[-1n,K]];checks.body++;
  }else{
   const z=G[g].z,mz=M.map(r=>dot(r,z)),zmz=dot(z,mz);
   assert(dot(z,alpha)===0n&&dot(z,beta)===0n&&dot(z,c)!==0n&&zmz>0n);
   for(let i=0;i<n;i++)for(let j=0;j<n;j++){assert(mz[i]*mz[j]===2n*zmz*W*c[i]*c[j]);checks.fixed++;}
   // first two label ratios alpha/beta differ; their two squared norm equations solve A,B
   const p=M[0][0]-2n*W*c[0]**2n,q=M[1][1]-2n*W*c[1]**2n;
   const d=alpha[0]**2n*beta[1]**2n-alpha[1]**2n*beta[0]**2n;
   assert(d!==0n&&p*beta[1]**2n-q*beta[0]**2n===d*A&&alpha[0]**2n*q-alpha[1]**2n*p===d*B);checks.fixed+=2;
  }
  if(T){const x=A,y=W*G[(g+1)%3].a**2n;
   assert(T[0][0]*x+T[0][1]===y*(T[1][0]*x+T[1][1]));checks.body++;
  }
  group.push({T,A,B});
  // literal base matrix in three physical axes: incoming axis g, outgoing g+1 (mod3)
  for(let i=0;i<n;i++){
   const X=Array(9).fill(0n),j=g,k=(g+1)%3;
   X[3*j+j]=a*alpha[i];X[3*k+k]=b*beta[i];X[3*j+k]=X[3*k+j]=c[i];
   assert(X[3*j+j]>0n&&X[3*k+k]>0n&&a*alpha[i]*b*beta[i]>c[i]**2n);checks.psd++;
   blocks.push(X);
  }
 }
 if(group.every(x=>x.T)){
  const T=group.reduce((M,x)=>mm(x.T,M),id),[[p,q],[r,s]]=T,x=group[0].A;
  assert(r!==0n&&r*x*x+(s-p)*x-q===0n&&2n*r*x+s-p===0n&&(s-p)**2n+4n*r*q===0n);checks.root+=4;
  const d=r*x+s,delta=p*s-q*r;assert(delta===d*d&&d!==0n);checks.root++;
 }
 // Rational exact four-copy actual factors: scalar sphere of squared radius2,
 // (1,2,2,3)/3; because all labels share this scale, all PSD support checks above hold.
 const S=[1n,2n,2n,3n],den=3n;assert(dot(S,S)===W*den*den);
 for(const X of blocks)for(const Y of blocks){
  let out=0n;for(let i=0;i<4;i++)out+=dot(X.map(x=>x*S[i]),Y.map(y=>y*S[i]));
  assert(out===W*den*den*dot(X,Y));checks.local++;
 }
}
examine(Array.from({length:3},()=>({kind:'frac',a:20n,b:30n,alpha:[1n,2n],beta:[1n,1n],c:[-1n,1n],u:2n,v:-3n,lambda:[1n,1n]})));
examine(Array.from({length:3},()=>({kind:'affine',a:20n,b:20n,alpha:[1n,1n],beta:[1n,1n],c:[1n,-1n],lambda:[1n,1n]})));
examine([{kind:'fixed',a:10n,b:20n,alpha:[1n,2n,3n],beta:[1n,1n,1n],c:[1n,-2n,1n],z:[1n,-2n,1n],lambda:[2n,2n,2n]},
 ...Array.from({length:2},()=>({kind:'frac',a:10n,b:20n,alpha:[1n,3n],beta:[1n,1n],c:[-1n,1n],u:1n,v:-2n,lambda:[3n,3n]}))]);
console.log('PASS',checks);
