"use strict";
const A=(x,m)=>{if(!x)throw Error(m)},mod=(x,m)=>((x%m)+m)%m;
const pow=(a,n)=>{let z=1n;for(;n>0n;n>>=1n){if(n&1n)z*=a;if(n>1n)a*=a}return z};
function vp(x,p){if(!x)return Infinity;let j=0;while(x%p===0n){x/=p;j++}return j}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
function divisors(a){return Array.from({length:a},(_,i)=>i+1).filter(i=>a%i===0)}
function mu(n){let v=1;for(let i=2;i*i<=n;i++){if(n%i===0){n/=i;v=-v;if(n%i===0)return 0;while(n%i===0)n/=i}}return n>1?-v:v}
function mp(a,e,m){let v=1n;while(e){if(e&1n)v=mod(v*a,m);a=mod(a*a,m);e>>=1n}return v}
function inv(a,m){let r=m,s=mod(a,m),u=0n,v=1n;while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v]}A(r===1n,"unit inverse");return mod(u,m)}
function mul(a,b){let z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z}
function trim(a){a=a.slice();while(a.length>1&&!a[a.length-1])a.pop();return a}
function rem(a,H){let l=H.length-1;if(!l)return [0n];let z=a.concat(Array(Math.max(0,l-a.length)).fill(0n));A(H[l]===1n,"monic");for(let i=z.length-1;i>=l;i--)for(let j=0;j<l;j++)z[i-l+j]-=z[i]*H[j];return z.slice(0,l)}
function div(a,H){let l=H.length-1,z=a.slice(),q=Array(Math.max(1,z.length-l)).fill(0n);for(let i=z.length-1;i>=l;i--){q[i-l]=z[i];for(let j=0;j<=l;j++)z[i-l+j]-=q[i-l]*H[j]}A(z.every(x=>x===0n),"cyclotomic exact quotient");return trim(q)}
const phis={};
function phi(q){if(phis[q])return phis[q];let a=Array(q+1).fill(0n);a[0]=-1n;a[q]=1n;for(let d of divisors(q))if(d<q)a=div(a,phi(d));return phis[q]=a}
function evalp(a,x,m){let z=0n;for(let i=a.length-1;i>=0;i--)z=mod(z*x+a[i],m);return z}
function det(A0){let A=A0.map(x=>x.slice()),n=A.length;if(!n)return 1n;let d=1n,sg=1n;for(let k=0;k<n-1;k++){if(!A[k][k]){let i=k+1;while(i<n&&!A[i][k])i++;if(i===n)return 0n;[A[k],A[i]]=[A[i],A[k]];sg=-sg}let t=A[k][k];for(let i=k+1;i<n;i++){for(let j=k+1;j<n;j++){let z=t*A[i][j]-A[i][k]*A[k][j];if(z%d)throw Error("det exact");A[i][j]=z/d}A[i][k]=0n}d=t}return sg*A[n-1][n-1]}
function norm(P,H){let d=H.length-1,cols=Array.from({length:d},(_,i)=>rem(Array(i).fill(0n).concat(P),H));return det(Array.from({length:d},(_,i)=>cols.map(x=>x[i])))}
function fieldRem(a,b,p){a=trim(a.map(x=>mod(x,p)));b=trim(b.map(x=>mod(x,p)));let i0=b.length-1,v=inv(b[i0],p);while(a.length>=b.length&&a.some(x=>x)){let n=a.length-b.length,c=mod(a[a.length-1]*v,p);for(let i=0;i<b.length;i++)a[i+n]=mod(a[i+n]-c*b[i],p);a=trim(a)}return a}
function fieldGcd(a,b,p){a=trim(a.map(x=>mod(x,p)));b=trim(b.map(x=>mod(x,p)));while(b.some(x=>x)){[a,b]=[b,fieldRem(a,b,p)]}let v=inv(a[a.length-1],p);return a.map(x=>mod(x*v,p))}
function bc(n,k){if(k>n)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v}
function tOrder(v,p){for(let i=0;i<v.length;i++){let s=0n;for(let a=i;a<v.length;a++)s+=bc(a,i)*v[a];if(mod(s,p)!==0n)return i}return v.length}
function weightBound(m,p){let n=1;while(m){n*=m%p+1;m=Math.floor(m/p)}return n}
const C={panels:0,cells:0,rows:0,nonzero:0,zero:0,nonzeroSignedZero:0,norms:0,localGrades:0,positiveContents:0,contentLayer:0,contentDivision:0,refinements:0,gcdMoments:0,normalizedDegrees:0,energyRows:0,energyOrbit:0,support:0,primePowerRows:0,chainZeros:0,powerTwo:0,bound:0,sharpBound:0,fibD0:0,weightExhaustive:0,weightSharp:0};
const weights=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
const W=(M,p)=>{let cs=[0n,-2n,-4n,4n,2n];return (2n*M+cs[Number(M%5n)])/5n-(2n*(M/p)+cs[Number((M/p)%5n)])/5n};
function fib(n){let a=0n,b=1n;for(let i=0n;i<n;i++)[a,b]=[b,a+b];return a}
function panel(pn,n,prev){let p=BigInt(pn),q=pn-1,h=q/2,H=phi(q),d=H.length-1,N=pn**(n-1),M=p**BigInt(n),K=Math.max(d+1,n+1),prec=p**BigInt(K),js=Array.from({length:q},(_,i)=>i).filter(i=>gcd(i,q)===1),fac=divisors(q).filter(x=>x>1&&divisors(x).length===2);
 let prim=2n;while(fac.some(l=>mp(prim,BigInt(q/l),p)===1n))prim++;
 let tau=prim;for(let i=1;i<K;i++)tau=mp(tau,p,prec);
 let roots=js.map(j=>mp(tau,BigInt(q-j),prec)),rows=[],vals=[],grades=[],sCount=0,E=0n,active=0n,minA=Array(d).fill(Infinity),wTotal=0n;
 let cdiv=1,oddPrime=0,oddCount=0,odd=q;while(odd%2===0)odd/=2;let o=odd;for(let l=3;l<=o;l+=2)if(o%l===0){oddCount++;oddPrime=l;while(o%l===0)o/=l}if(oddCount===1)cdiv=h/oddPrime;
 for(let a=0;a<N;a++){
  let row=[];for(let t=0;t<q;t++){let b=mod(mp(tau,BigInt(t),M)*mp(1n+p,BigInt((N-a)%N),M),M);A(b>0n&&b%p!==0n,"actual unit cell");row.push(BigInt(weights[Number(M%5n)][Number(b%5n)]));C.cells++}
  A(row.slice(h).every((x,i)=>x===-row[i]),"antipodes");let P=row.slice(0,h),s=P.filter(x=>x!==0n).length;wTotal+=BigInt(2*s);rows.push(P);C.rows++;
  let r=rem(P,H),nonzero=r.some(x=>x!==0n),v=roots.map(x=>evalp(P,x,prec));vals.push(v);
  let energy=0n;for(let t=0;t<h;t++)for(let l=0;l<h;l++){let Ram=divisors(gcd(q,t-l)).reduce((a,b)=>a+BigInt(b*mu(q/b)),0n);energy+=P[t]*P[l]*Ram}
  A(energy>=0n&&(energy>0n)===nonzero&&energy<=BigInt(h*s),"primitive energy/nonzero");E+=4n*energy;C.energyRows++;
  if(nonzero){sCount++;C.nonzero++;let nr=norm(P,H);A(nr!==0n,"nonzero algebraic norm");let z=v.map(x=>vp(x,p));A(z.every(x=>x<K)&&z.reduce((x,y)=>x+y,0)===vp(nr,p),"norm split valuations");grades.push(z);for(let j=0;j<d;j++)minA[j]=Math.min(minA[j],z[j]);C.norms++;C.localGrades+=d}
  else {C.zero++;if(s)C.nonzeroSignedZero++;A(v.every(x=>x===0n),"actual zero row");grades.push(Array(d).fill(Infinity))}
  if(oddCount===0){A(nonzero===(s>0)&&energy===BigInt(h*s),"power2 energy");C.powerTwo++}
  if(oddCount===1){let alt=0n,def=0n;for(let r0=0;r0<cdiv;r0++){let X=Array.from({length:oddPrime},(_,i)=>P[r0+i*cdiv]*(i%2?-1n:1n));alt+=X.reduce((a,b)=>a+b,0n)**2n;for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++)def+=(X[i]-X[j])**2n}
   A(energy===BigInt(h*s)-BigInt(cdiv)*alt&&energy===BigInt(cdiv)*def,"chain energy");A((def>0n)===nonzero,"chain cancellation");C.primePowerRows++;if(!nonzero)C.chainZeros++}
 }
 A(sCount>0&&minA.every(x=>x<Infinity)&&wTotal===W(M,p),"actual nonzero/support");let sumA=minA.reduce((a,b)=>a+b,0);C.positiveContents+=minA.filter(x=>x>0).length;
 for(let a=0;a<N;a++)if(grades[a][0]<Infinity){let s=rows[a].filter(x=>x!==0n).length;A(pow(p,BigInt(sumA))<=pow(BigInt(s),BigInt(d)),"norm bound");A(pow(p,BigInt(2*sumA))*pow(BigInt(d),BigInt(d))<=pow(BigInt(h*s),BigInt(d)),"row energy bound")}
 A(4*sumA<3*d,"uniform content");C.bound++;if(h*h<pn*d){A(2*sumA<d,"sharp content");C.sharpBound++}
 let orbit=0n;for(let l of divisors(q)){let V=0n;for(let P of rows){let full=P.concat(P.map(x=>-x)),G=Array(q/l).fill(0n);for(let t=0;t<q;t++)G[t%(q/l)]+=full[t];V+=G.reduce((z,x)=>z+x*x,0n)}if(l%2===0)A(V===0n,"even orbit zero");orbit+=BigInt(mu(l)*q/l)*V}
 A(orbit===E&&E>0n&&E<=BigInt(q)*wTotal,"exact orbit energy");C.energyOrbit++;
 let Bn=1;
 for(let j=0;j<d;j++){let m=minA[j],v=vals.map(x=>mod(x[j]/p**BigInt(m),p));A(vals.every(x=>x[j]%p**BigInt(m)===0n),"content divide");let ord=tOrder(v,p),w=v.filter(x=>x!==0n).length,b=weightBound(ord,pn);A(ord<N&&w>=b&&w<=sCount,"normalized support");Bn=Math.max(Bn,b);C.normalizedDegrees++}
 A(sCount>=Bn&&pow(p,BigInt(2*sumA))*pow(BigInt(4*d*sCount),BigInt(d))<=pow(E,BigInt(d))&&pow(p,BigInt(2*sumA))*pow(BigInt(4*d*Bn),BigInt(d))<=pow(E,BigInt(d)),"aggregate energy support");C.support++;
 if(oddCount===0)A(BigInt(sCount*q)>=wTotal,"power2 support");if(oddCount===1)A(BigInt(sCount)*BigInt(4*cdiv*cdiv*(oddPrime*oddPrime-1))>=E,"chain support");
 let layerSum=0;for(let k=1;k<=Math.max(...minA)+1;k++){let pk=p**BigInt(k),sel=roots.filter((x,j)=>minA[j]>=k),G=[1n];for(let x of sel)G=mul(G,[mod(-x,pk),1n]).map(y=>mod(y,pk));A(rem(H,G).every(x=>mod(x,pk)===0n),"split divisor Phi");for(let P of rows){A(rem(P,G).every(x=>mod(x,pk)===0n),"split divisor row");C.contentDivision++}for(let j=0;j<d;j++)A((rows.every(P=>evalp(P,roots[j],pk)===0n))===(minA[j]>=k),"exact content root set");layerSum+=sel.length;C.contentLayer++}
 A(layerSum===sumA,"content layer sum");
 let gg=H.map(x=>mod(x,p)),orders=Array.from({length:d},(_,j)=>tOrder(vals.map(v=>v[j]),p));
 for(let i=0;i<N;i++){let mm=Array(h).fill(0n);for(let a=i;a<N;a++){let bin=bc(a,i);for(let t=0;t<h;t++)mm[t]=mod(mm[t]+bin*rows[a][t],p)}gg=fieldGcd(gg,mm,p);A(gg.length-1===orders.filter(x=>x>=i+1).length,"moment gcd histogram");C.gcdMoments++}
 A(gg.length-1===minA.filter(x=>x>=1).length,"last moment/content");
 if(prev){for(let a=0;a<prev.rows.length;a++)for(let t=0;t<h;t++){let z=0n;for(let b=a;b<N;b+=prev.rows.length)z+=rows[b][t];A(z===prev.rows[a][t],"literal row refinement");C.refinements++}A(minA.every((a,j)=>a<=prev.minA[j]),"nested content")}
 let chi=pn%5===1||pn%5===4?1n:-1n,F=fib(p-chi),sum=vals.reduce((a,v)=>a+v[0],0n);
 A(F%p===0n&&F%(p*p)!==0n&&mod(2n*sum,p)===mod(chi*F/p,p),"actual fixed nonexceptional Fibonacci");C.fibD0++;C.panels++;return {rows,minA};
}
for(let p of [3,7,11,13,17,19,23,31]){let prev=null;for(let n=1;n<=(p===3||p===7?3:2);n++)prev=panel(p,n,prev)}
// Pure algebra support theorem exact exhaustive finite coefficient controls.
for(let [p0,N] of [[2,8],[3,3],[3,9],[5,5]]){let p=BigInt(p0),num=p0**N;
 for(let k=1;k<num;k++){let v=Array(N).fill(0n),x=k;for(let i=0;i<N;i++){v[i]=BigInt(x%p0);x=Math.floor(x/p0)}let m=tOrder(v,p),w=v.filter(x=>x!==0n).length;A(m<N&&w>=weightBound(m,p0),"exhaustive digit weight");C.weightExhaustive++}
 for(let m=0;m<N;m++){let v=Array(N).fill(0n);for(let i=0;i<=m;i++)v[i]=mod(bc(m,i)*((m-i)%2?-1n:1n),p);A(tOrder(v,p)===m&&v.filter(x=>x!==0n).length===weightBound(m,p0),"sharp monomial");C.weightSharp++}
}
console.log(JSON.stringify(C));
