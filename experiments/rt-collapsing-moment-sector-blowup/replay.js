const assert=require('node:assert/strict');
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b;}let d=gcd(a,b);return [a/d,b/d];}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0;},max=(a,b)=>cmp(a,b)>=0?a:b,zero=Q(0),one=Q(1),four=Q(4),eq=(a,b)=>assert.deepEqual(a,b),le=(a,b)=>assert(cmp(a,b)<=0),pos=a=>assert(cmp(a,zero)>0),sum=a=>a.reduce(add,zero);
let panels=0,atoms=0,aux=0,balances=0,perAtom=0,linear=0,mixed=0,scaled=0;
for(let d=12;d<=45;d++)for(let nx=2;nx<=5;nx++)for(let ny=2;ny<=5;ny++){
 const B=2+nx,N=2+nx+ny,lambda=Q(1,d),u=Array.from({length:nx},(_,i)=>Q(i+1,d)),v=Array.from({length:ny},(_,j)=>Q(j+1,d+1)),alpha=Array.from({length:nx},(_,i)=>Q(d+i,d)),beta=Array.from({length:ny},(_,j)=>Q(d+j,d+1));
 const epsilon=[...u,...v].reduce(max,zero);let L=zero;let P=[],selected=[];
 for(let i=0;i<nx;i++)for(let j=0;j<ny;j++){
  if((i+j+d)%4===0&&i>0&&j>0)continue;
  let den=add(mul(u[i],beta[j]),mul(v[j],alpha[i]));pos(den);
  let q=sub(beta[j],mul(lambda,epsilon));pos(q);
  L=max(L,max(add(one,div(add(alpha[i],mul(lambda,epsilon)),q)),add(one,div(beta[j],alpha[i]))));
  const za=Q(1+(i+j)%3,2),zb=Q(2+(i+2*j)%3,3);
  P.push([i,j]);selected.push([i,j,za,zb,den]);
 }
 let M=Array.from({length:N},()=>Array.from({length:N},()=>zero));
 function put(i,j,za,zb,den,check){
  const zz=add(za,zb),zx=div(sub(mul(beta[j],zz),mul(mul(v[j],lambda),zb)),den),zy=div(add(mul(alpha[i],zz),mul(mul(u[i],lambda),zb)),den);
  pos(zx);pos(zy);
  eq(sub(zz,add(mul(u[i],zx),mul(v[j],zy))),zero);
  eq(add(sub(mul(alpha[i],zx),mul(beta[j],zy)),mul(lambda,zb)),zero);balances+=2;
  if(check){
   le(zz,mul(epsilon,add(zx,zy)));
   le(zz,mul(mul(epsilon,L),zx));le(zz,mul(mul(epsilon,L),zy));
   le(mul(four,mul(za,zb)),mul(sq(mul(epsilon,L)),mul(zx,zy)));perAtom+=4;atoms++;
  }else aux++;
  const z=Array.from({length:N},()=>zero);z[0]=za;z[1]=zb;z[2+i]=zx;z[B+j]=zy;
  for(let r=0;r<N;r++)for(let s=r;s<N;s++){M[r][s]=add(M[r][s],mul(z[r],z[s]));M[s][r]=M[r][s];}
 }
 for(const [i,j,za,zb,den] of selected){put(i,j,za,zb,den,true);if((i+j)%2===0){put(i,j,za,zero,den,false);put(i,j,zero,zb,den,false);}}
 const JX=Array.from({length:nx},(_,i)=>2+i),JY=Array.from({length:ny},(_,i)=>B+i);
 const eL=mul(epsilon,L),Lab=M[0][1];pos(Lab);
 for(const J of [JX,JY]){le(Lab,mul(eL,sum(J.map(i=>M[i][1]))));le(Lab,mul(eL,sum(J.map(i=>M[0][i]))));linear+=2;}
 le(mul(four,Lab),mul(sq(eL),sum(P.map(([i,j])=>M[2+i][B+j]))));mixed++;
 // Algebra-accounting control: synthetic positive coefficients and exact
 // pair normalization identities, without claiming all physical gates.
 const t=Q(d-1,d),k=Q(2),Cab=Q(3,2),na=Q(2),pib=div(mul(t,Lab),mul(mul(Cab,k),na));
 let n=Array.from({length:N},()=>one),pi=Array.from({length:N},()=>one),CiB=Array.from({length:N},()=>one),CAi=Array.from({length:N},()=>one);
 n[0]=na;pi[1]=pib;
 for(const i of [...JX,...JY]){
  CiB[i]=Q(d+i,d);CAi[i]=Q(d+i+1,d);
  n[i]=div(mul(t,M[i][1]),mul(mul(CiB[i],k),pib));
  pi[i]=div(mul(t,M[0][i]),mul(mul(CAi[i],k),na));
 }
 let denom=n.reduce((l,x)=>l*x[1]/gcd(l,x[1]),1n);
 for(let i=0;i<N;i++){n[i]=mul(n[i],Q(denom));pi[i]=div(pi[i],Q(denom));assert(n[i][1]===1n);}
 eq(Lab,mul(div(Cab,t),mul(k,mul(n[0],pi[1]))));scaled++;
 for(const i of [...JX,...JY]){
  eq(M[i][1],mul(div(CiB[i],t),mul(k,mul(n[i],pi[1]))));
  eq(M[0][i],mul(div(CAi[i],t),mul(k,mul(n[0],pi[i]))));scaled+=2;
 }
 for(const J of [JX,JY]){
  le(mul(n[0],Cab),mul(eL,sum(J.map(i=>mul(n[i],CiB[i])))));
  le(mul(pi[1],Cab),mul(eL,sum(J.map(i=>mul(pi[i],CAi[i])))));scaled+=2;
 }
 let cross=[];
 for(const [i,j] of P){const x=2+i,y=B+j,Cxy=div(mul(t,M[x][y]),mul(k,mul(n[x],pi[y])));
  pos(Cxy);eq(M[x][y],mul(div(Cxy,t),mul(k,mul(n[x],pi[y]))));cross.push(mul(Cxy,mul(n[x],pi[y])));scaled++;
 }
 le(mul(four,mul(Cab,mul(n[0],pi[1]))),mul(sq(eL),sum(cross)));scaled++;panels++;
}
console.log(JSON.stringify({panels,atoms,aux,balances,perAtom,linear,mixed,scaled}));
