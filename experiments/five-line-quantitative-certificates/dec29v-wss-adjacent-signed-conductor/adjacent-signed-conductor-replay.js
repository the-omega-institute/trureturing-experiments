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

const C={synthetic:0,compatiblePlateau:0,compatibleDrop:0,mismatch:0,largeDrop:0,wholeReplica:0,precisionBoundary:0,actualPanels:0,actualBranches:0,actualCells:0,actualNorms:0,actualLocalGrades:0,algebraicZeroDiff:0,actualPlateau:0,actualDrop:0,actualMismatch:0,actualConductorBounds:0,actualD0:0,aggregateEnergy:0,diffSupport:0,refinements:0};
function add(a,b){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n))}
function tp(n){return Array.from({length:n+1},(_,i)=>bc(n,i)*((n-i)%2?-1n:1n))}
function at(a,i){return a[i]||0n}
function mval(v,p){return Math.min(...v.map(x=>vp(x,p)))}
function first(v,p,content){let w=v.map(x=>{A(x%p**BigInt(content)===0n,"content exact");return mod(x/p**BigInt(content),p)});let ord=tOrder(w,p),lead=0n;A(ord<v.length,"nonzero first degree");for(let a=ord;a<w.length;a++)lead+=w[a]*bc(a,ord);return {ord,lead:mod(lead,p),w}}
function calc(F,N,p,actual=false){
 const pn=Number(p),H=(pn-1)*N;A(F.length===pn*N,"fine length");let coarse=Array(N).fill(0n),diff=Array(H).fill(0n);
 for(let a=0;a<N;a++){for(let i=0;i<pn;i++)coarse[a]+=F[a+i*N];for(let i=0;i<pn-1;i++)diff[a+i*N]=F[a+i*N]-F[a+(pn-1)*N]}
 let a=mval(coarse,p),b=mval(F,p),delta=mval(diff,p);if(!Number.isFinite(a)||!Number.isFinite(delta)||!Number.isFinite(b))return null;
 let k=Math.min(a,delta),aa=first(coarse,p,a),bb=first(F,p,b),dd=first(diff,p,delta),m=H*delta+dd.ord,Z=Array(N).fill(0n);
 for(let r=0;r<N;r++){let z=coarse[r];for(let i=0;i<pn-1;i++)z-=diff[r+i*N];A(z===p*F[r+(pn-1)*N]&&z%p**BigInt(k)===0n,"last sibling identity");Z[r]=mod(z/p**BigInt(k),p)}
 let mismatch=Z.some(x=>x!==0n);
 A(b===(mismatch?k-1:k)&&a>=b&&delta>=b,"content transition");A((delta>=b+1)===mismatch&&(bb.ord>=H)===mismatch,"mismatch iff");A((a>b)===(bb.ord>=N),"drop iff");
 if(mismatch){let z=tOrder(Z,p),l=mod(Z.reduce((s,x,i)=>s+(i>=z?x*bc(i,z):0n),0n),p);A(bb.ord===H+z&&bb.lead===l,"mismatch degree and sign");
  A(bb.w.every((x,i)=>x===Z[i%N])&&bb.w.filter(x=>x!==0n).length===pn*Z.filter(x=>x!==0n).length,"whole sibling replication");C.wholeReplica++;
  if(a>k)A(m===b*H+bb.ord&&dd.ord<N,"large drop mismatch");
  else if(delta>k||dd.ord>=N)A(bb.ord===H+aa.ord,"lower mismatch only");
 }else if(a===k){A(delta===k&&bb.ord===aa.ord&&bb.lead===aa.lead&&dd.ord===aa.ord&&dd.lead===aa.lead&&m===b*H+bb.ord,"compatible plateau");}
 else A(delta===k&&dd.ord>=N&&bb.ord===dd.ord&&bb.lead===dd.lead&&m===b*H+bb.ord,"compatible strict drop");
 if(a>=b+2){A(a>k&&m===b*H+bb.ord&&m<(b+1)*H+N,"large drop bound");C.largeDrop++}
 A(m>=b*H+Math.min(bb.ord,H),"degree-grade lower");
 if(actual){C.actualBranches++;if(a>b)C.actualDrop++;else C.actualPlateau++;if(mismatch)C.actualMismatch++}
 else {C.synthetic++;if(mismatch)C.mismatch++;else if(a===k)C.compatiblePlateau++;else C.compatibleDrop++}
 return {a,b,delta,m,upper:dd.ord,coarseOrd:aa.ord,fineOrd:bb.ord,lead:bb.lead,mismatch,upperWeight:dd.w.filter(x=>x!==0n).length};
}
function synth(N,p,a,del,dc,du,coLead,upLead,extra=false){
 let H=(Number(p)-1)*N,co=tp(dc).map(x=>x*coLead*p**BigInt(a)),up=tp(du).map(x=>x*upLead*p**BigInt(del));
 if(extra&&dc+1<N)co=add(co,tp(dc+1).map(x=>x*p**BigInt(a)));
 let F=Array(Number(p)*N).fill(0n);
 for(let r=0;r<N;r++){let z=at(co,r);for(let i=0;i<Number(p)-1;i++)z-=at(up,r+i*N);if(z%p!==0n)return;let last=z/p;F[r+(Number(p)-1)*N]=last;for(let i=0;i<Number(p)-1;i++)F[r+i*N]=last+at(up,r+i*N)}
 let t=calc(F,N,p);A(t&&t.a===a&&t.delta===del&&t.coarseOrd===dc&&t.upper===du,"synthetic prescribed components");
}
for(let [pn,N] of [[3,1],[3,3],[3,9],[7,1],[7,7],[11,1]]){let p=BigInt(pn),H=(pn-1)*N;for(let a of [0,1,2,3])for(let del of [0,1,2,3])for(let dc of [...new Set([0,N-1])])for(let du of [...new Set([0,N-1,N,H-1])])for(let x of [1n,2n])for(let y of [1n,2n])synth(N,p,a,del,dc,du,x,y,dc===0);
 for(let k of [1,2,3]){let F=Array(pn*N).fill(0n),G=F.slice();F[0]=p**BigInt(k);for(let i=0;i<pn;i++)G[i*N]=p**BigInt(k-1);G[0]+=p**BigInt(k+1);let a=calc(F,N,p),b=calc(G,N,p);A(a.b===k&&b.b===k-1&&!a.mismatch&&b.mismatch&&a.a===k&&b.a===k,"precision boundary");C.precisionBoundary++}
}
const weights=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
function rr(P,H){return rem(P,H).some(x=>x!==0n)}
function ram(q,k){return BigInt(divisors(gcd(q,k)).reduce((s,d)=>s+d*mu(q/d),0))}
function energy(P,q){let z=0n;for(let i=0;i<P.length;i++)for(let j=0;j<P.length;j++)z+=P[i]*P[j]*ram(q,i-j);return 4n*z}
function rows(p,n,tau){let q=Number(p)-1,h=q/2,N=Number(p)**(n-1),M=p**BigInt(n),R=[];
 for(let a=0;a<N;a++){let P=[];for(let t=0;t<q;t++){let b=mod(mp(tau,BigInt(t),M)*mp(1n+p,BigInt((N-a)%N),M),M);A(b&&b%p,"unit cell");let w=BigInt(weights[Number(M%5n)][Number(b%5n)]);if(t<h)P.push(w);else A(w===-P[t-h],"literal antipodes");C.actualCells++}R.push(P)}
 return R;
}
function actualPanel(pn,n){let p=BigInt(pn),q=pn-1,h=q/2,N=pn**(n-1),H=(pn-1)*N,Phi=phi(q),d=Phi.length-1,K=Math.max(d+2,n+2),prec=p**BigInt(K),js=Array.from({length:q},(_,i)=>i).filter(i=>gcd(i,q)===1),fac=divisors(q).filter(x=>x>1&&divisors(x).length===2),t0=2n;while(fac.some(l=>mp(t0,BigInt(q/l),p)===1n))t0++;let tau=t0;for(let i=1;i<K;i++)tau=mp(tau,p,prec);let roots=js.map(j=>mp(tau,BigInt(q-j),prec)),L=rows(p,n,tau),U=rows(p,n+1,tau),grades=[],deltaTot=0,mTot=0,bTot=0,miss=0,uBound=1;
 for(let a=0;a<N;a++)for(let t=0;t<h;t++){let z=0n;for(let i=0;i<pn;i++)z+=U[a+i*N][t];A(z===L[a][t],"actual row refinement");C.refinements++}
 for(let j=0;j<d;j++){let v=U.map(P=>mod(2n*evalp(P,roots[j],prec),prec)),T=calc(v,N,p,true);A(T&&T.delta<d&&T.m<d*H,"primitive conductor");for(let a=0;a<N;a++){let s=0n;for(let i=0;i<pn;i++)s+=v[a+i*N];A(mod(s,prec)===mod(2n*evalp(L[a],roots[j],prec),prec),"actual coefficient refinement")}
 deltaTot+=T.delta;mTot+=T.m;bTot+=T.b;miss+=T.mismatch?1:0;uBound=Math.max(uBound,weightBound(T.upper,pn));grades.push(T);}
 let chi=pn%5===1||pn%5===4?1n:-1n,qfib=p-chi,fa=0n,fb=1n;for(let i=0n;i<qfib;i++)[fa,fb]=[fb,fa+fb];let f0=mod(U.reduce((v,P)=>v+2n*evalp(P,roots[0],prec),0n),p);A(fa%p===0n&&fa%(p*p)!==0n&&f0===mod(chi*fa/p,p)&&grades[0].m===0,"actual fixed golden D0");C.actualD0++;
 A(deltaTot<d&&mTot<=(2*d-1)*H-d&&miss<=deltaTot-bTot,"joint actual conductors");C.actualConductorBounds++;
 let Ediff=0n,S=0;
 for(let a=0;a<N;a++)for(let i=0;i<pn;i++)for(let j=i+1;j<pn;j++){let P=U[a+i*N].map((x,t)=>x-U[a+j*N][t]),E=energy(P,q),nz=rr(P,Phi);A((E>0n)===nz,"difference energy nonzero");Ediff+=E;if(!nz){C.algebraicZeroDiff++;continue}S++;let nr=norm(P,Phi);A(nr!==0n&&vp(nr,p)>=deltaTot&&abs(nr)<p**BigInt(d),"uniform algebraic norm");
 let v=roots.map(r=>vp(evalp(P,r,prec),p));A(v.every((x,i)=>x>=grades[i].delta&&x<K)&&v.reduce((a,b)=>a+b,0)===vp(nr,p),"exact pair local grades");C.actualNorms++;C.actualLocalGrades+=d}
 A(S>0&&S>=uBound,"actual difference support");C.diffSupport++;
 let Ec=L.reduce((s,P)=>s+energy(P,q),0n),Ef=U.reduce((s,P)=>s+energy(P,q),0n);A(Ediff===p*Ef-Ec&&Ediff>0n,"adjacent primitive variance");
 A(pow(p,BigInt(2*deltaTot))*pow(BigInt(4*d*S),BigInt(d))<=pow(Ediff,BigInt(d)),"aggregate conductor support");C.aggregateEnergy++;C.actualPanels++;
}
function abs(x){return x<0n?-x:x}
for(let p of [3,7,11,13,17,19,23,31])actualPanel(p,1);
for(let p of [3,7,11])actualPanel(p,2);actualPanel(3,3);
console.log(JSON.stringify(C));
