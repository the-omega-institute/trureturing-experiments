function run(q){
'use strict';
const assert=b=>{if(!b)throw Error('assertion')},abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},lcm=(a,b)=>abs(a*b)/gcd(a,b);
const F=(a,b=1n)=>{assert(b!==0n);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
const fa=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),fm=(x,y)=>F(x[0]*y[0],x[1]*y[1]),fn=x=>[-x[0],x[1]],fs=(x,y)=>fa(x,fn(y)),fd=(x,y)=>F(x[0]*y[1],x[1]*y[0]),fe=(x,y)=>x[0]===y[0]&&x[1]===y[1];
const Q=(a,b=0n,den=1n)=>[F(a,den),F(b,den)], qa=(x,y)=>[fa(x[0],y[0]),fa(x[1],y[1])],qn=x=>[fn(x[0]),fn(x[1])],qs=(x,y)=>qa(x,qn(y)),qm=(x,y)=>[fa(fm(x[0],y[0]),fm(q,fm(x[1],y[1]))),fa(fm(x[0],y[1]),fm(x[1],y[0]))],qe=(x,y)=>fe(x[0],y[0])&&fe(x[1],y[1]);
function qsign(x){const [a,b]=x;if(a[0]===0n)return b[0]<0n?-1:b[0]>0n?1:0;if(b[0]===0n)return a[0]<0n?-1:1;if((a[0]>0n)===(b[0]>0n))return a[0]>0n?1:-1;let d=fs(fm(a,a),fm(q,fm(b,b)));assert(d[0]!==0n);return d[0]>0n?(a[0]>0n?1:-1):(b[0]>0n?1:-1)}
const qsum=x=>x.reduce(qa,Q(0n)),qdot=(a,b)=>qsum(a.map((x,i)=>qm(x,b[i]))),qsc=(A,t)=>A.map(r=>r.map(x=>qm(x,t))),qplus=(A,B)=>A.map((r,i)=>r.map((x,j)=>qa(x,B[i][j]))),qP=n=>n.map(x=>n.map(y=>qm(x,y)));
const I=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>Q(i===j?1n:0n)));
const E=I.map((_,i)=>qP(I[i]));
const v=[[Q(1n),Q(1n),Q(1n)],[Q(0n,-1n),Q(-1n),Q(1n)],[[F(0n),fd(F(1n),q)],[F(0n),fn(fd(F(1n),q))],Q(1n)]];
const t=v.map(x=>qdot(x,x)),P=v.map((x,i)=>qsc(qP(x),[fd(F(1n),t[i][0]),F(0n)])),d=P.map(X=>X.map((r,i)=>r[i][0]));
const cancel=[[1,2,0],[0,1,2],[0,2,1]],pairs=[];
for(let i=0;i<3;i++)for(let k=i+1;k<3;k++)pairs.push([i,k]);
let specs=[];
const basis=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>F(i===j?1n:0n)));
const Id=[F(1n),F(1n),F(1n),F(0n),F(0n),F(0n)];
const fvec=(a,b)=>a.map((x,i)=>fa(x,b[i])),fscale=(a,t)=>a.map(x=>fm(x,t));
for(const x of basis)specs.push(x);
for(let i=0;i<3;i++)specs.push(fvec(Id,fscale(basis[3+i],F(-1n))));
let count={psd:0,gram:0,axisWeighted:0,pairSelector:0,cancel:0,holonomy:0,rationalMix:0,sign:0};
for(let i=0;i<3;i++)for(let j of [1,2]){
 let eps=[F(1n,4n),fd(d[i][1],fm(F(2n),d[i][0])),fd(d[i][2],fm(F(2n),d[i][0]))].reduce((a,b)=>fs(a,b)[0]<0n?a:b);let w=[fa(F(1n),eps),F(1n),F(1n)];w[j]=fs(F(1n),fm(eps,fd(d[i][0],d[i][j])));
 assert(w.every(x=>x[0]>0n));assert(fe(w.reduce((s,x,k)=>fa(s,fm(x,d[i][k])),F(0n)),F(1n)));count.axisWeighted++;
 let x=[...w.map(z=>fd(F(1n),z)),...Array(3).fill(F(0n))];x[3+i]=F(-1n);specs.push(x);
}
for(let z=0;z<3;z++){
 const [i,k]=pairs[z],[j,l,m]=cancel[z],w=[F(2n),F(2n),F(2n)];w[m]=F(1n);
 assert(qe(qa(qm(v[i][j],v[k][j]),qm(v[i][l],v[k][l])),Q(0n)));count.cancel++;
 const ell=u=>w.reduce((s,x,h)=>fa(s,fm(x,d[u][h])),F(0n));
 const b2=fm(d[i][m],d[k][m]),ci=fd(F(1n),fa(ell(i),F(1n))),ck=fd(F(1n),fa(ell(k),b2));
 assert(fe(fm(fs(F(1n),fm(ci,ell(i))),fs(F(1n),fm(ck,ell(k)))),fm(fm(ci,ck),b2)));count.pairSelector++;
 let x=[...w.map(z=>fd(F(1n),z)),...Array(3).fill(F(0n))];x[3+i]=fn(ci);x[3+k]=fn(ck);specs.push(x);
}
const det0=A=>A.length===0?Q(1n):qsum(A.map((r,i)=>qm(Q(i%2?-1n:1n),qm(r[0],det0(A.filter((_,j)=>i!==j).map(x=>x.slice(1)))))));
const sub0=(A,ix)=>ix.map(i=>ix.map(j=>A[i][j]));
const Sm=qplus(E[1],qplus(P[0],P[1])),Sp=Sm.map(r=>r.map(x=>[x[0],fn(x[1])]));
const shift=(A,t)=>qplus(A,qsc(I,[fn(t),F(0n)]));let tau=null;
for(let den=2n;tau===null;den*=2n)for(let k=1n;k<den;k++){
 const t=F(k,den),minus=shift(Sm,t),plus=shift(Sp,t);
 if([1,2,3].every(n=>qsign(det0(sub0(minus,[0,1,2].slice(0,n))))>0)&&[1,2,3,4,5,6,7].some(mask=>qsign(det0(sub0(plus,[0,1,2].filter(i=>mask>>i&1))))<0)){tau=t;break}
}
specs.push([fa(q,F(3n)),fa(q,F(3n)),fa(q,F(3n)),F(-3n),fn(fa(q,F(2n))),fn(fa(q,F(2n)))]);
specs.push(fvec(fvec(fvec(basis[1],basis[3]),basis[4]),fscale(Id,fn(tau))));
assert(specs.length===20);
const anchors=E.concat(P),zero=I.map(r=>r.map(()=>Q(0n)));
const labels=specs.map(s=>s.reduce((A,c,i)=>qplus(A,qsc(anchors[i],[c,F(0n)])),zero));
const qdet=A=>A.length===0?Q(1n):qsum(A.map((r,i)=>qm(Q(i%2?-1n:1n),qm(r[0],qdet(A.filter((_,j)=>i!==j).map(x=>x.slice(1)))))));
const sub=(A,ix)=>ix.map(i=>ix.map(j=>A[i][j]));
for(let A of labels)for(let mask=1;mask<8;mask++){
 let ix=[0,1,2].filter(i=>mask>>i&1);assert(qsign(qdet(sub(A,ix)))>=0);count.psd++;
}
let M=labels.map(X=>labels.map(Y=>{let z=qdot(X.flat(),Y.flat());assert(z[1][0]===0n&&z[0][0]>=0n);count.gram++;return z[0]}));
let D=M.flat().reduce((a,x)=>lcm(a,x[1]),1n);
for(const x of M.flat())assert((D*D*x[0])%x[1]===0n);
const final=labels[19];assert([1,2,3].every(n=>qsign(qdet(sub(final,[0,1,2].slice(0,n))))>0));
let conj=final.map(r=>r.map(x=>[x[0],fn(x[1])]));
assert(qe(qs(qdet(final),qdet(conj)),[F(0n),fd(F(4n),fm(F(3n),fa(q,F(2n))))]));assert([1,2,3,4,5,6,7].some(mask=>qsign(qdet(sub(conj,[0,1,2].filter(i=>mask>>i&1))))<0));count.sign+=2;
const fmat=A=>A.map(r=>r.map(x=>F(BigInt(x)))),zeros=(r,c)=>Array.from({length:r},()=>Array(c).fill(F(0n)));
const ftr=A=>A[0].map((_,i)=>A.map(r=>r[i])),fdot=(a,b)=>a.reduce((s,x,i)=>fa(s,fm(x,b[i])),F(0n)),fmm=(A,B)=>A.map(r=>ftr(B).map(c=>fdot(r,c)));
const fadd=(A,B)=>A.map((r,i)=>r.map((x,j)=>fa(x,B[i][j]))),fsc=(A,t)=>A.map(r=>r.map(x=>fm(x,t))),feye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>F(i===j?1n:0n)));
const fsame=(A,B)=>{for(let i=0;i<A.length;i++)for(let j=0;j<A[0].length;j++)assert(fe(A[i][j],B[i][j]));};
const J=feye(2),G=[[F(1n),F(0n)],[F(0n),q]],Gi=[[F(1n),F(0n)],[F(0n),fd(F(1n),q)]],R=[[F(0n),q],[F(1n),F(0n)]];
const star=X=>fmm(fmm(Gi,ftr(X)),G);
fsame(star(R),R);fsame(fmm(R,R),fsc(J,q));count.holonomy+=8;
const A=[J,R,fsc(R,fd(F(-1n),q))],B=[J,fsc(J,F(-1n)),fsc(R,fd(F(1n),q))],U=[A,B,[J,J,J]];
for(let w=0;w<3;w++){const [i,k]=pairs[w],[j,l,m]=cancel[w];fsame(fadd(fmm(star(U[j][i]),U[j][k]),fmm(star(U[l][i]),U[l][k])),zeros(2,2));count.holonomy+=4}
const Hdiag=[F(1n),q,F(1n),q,F(1n),q];
const star63=X=>ftr(X).map((r,i)=>r.map((x,j)=>fd(fm(x,Hdiag[j]),G[i][i])));
const AX=Array.from({length:3},(_,i)=>feye(6).map((r,j)=>Math.floor(j/2)===i?r:Array(6).fill(F(0n))));
const LP=A.map((x,i)=>{const col=x.concat(B[i],J);return fsc(fmm(col,star63(col)),d[i][2])});
const mixAnchors=AX.concat(LP),mix=specs.map(s=>s.reduce((X,c,i)=>fadd(X,fsc(mixAnchors[i],c)),zeros(6,6)));
const H=mix[18],hBlocks=[[J,R,fsc(J,F(-1n))],[star(R),fsc(J,q),fsc(R,F(-1n))],[fsc(J,F(-1n)),fsc(star(R),F(-1n)),J]];
for(let i=0;i<6;i++)for(let j=0;j<6;j++){assert(fe(H[i][j],hBlocks[Math.floor(i/2)][Math.floor(j/2)][i%2][j%2]));count.holonomy++}
for(let i=0;i<6;i++)for(let j=0;j<2;j++){assert(fe(fa(H[i][j],H[i][j+4]),F(0n)));count.holonomy++}
function PSDmetric(X){let A=X.map((r,i)=>r.map((x,j)=>fm(Hdiag[i],x)));for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)assert(fe(A[i][j],A[j][i]));
 while(A.length){let p=A[0][0];if(p[0]<0n)return false;if(p[0]===0n){if(A[0].some(x=>x[0]!==0n))return false;A=A.slice(1).map(r=>r.slice(1));continue}A=A.slice(1).map((r,i)=>r.slice(1).map((x,j)=>fs(x,fd(fm(r[0],A[0][j+1]),p))));}return true}
for(let i=0;i<19;i++){assert(PSDmetric(mix[i]));count.rationalMix++}
assert(!PSDmetric(mix[19]));count.sign++;
for(let i=0;i<20;i++)for(let j=0;j<20;j++){const U=fmm(mix[i],mix[j]);assert(fe(U.reduce((s,r,k)=>fa(s,r[k]),F(0n)),fm(F(2n),M[i][j])));count.rationalMix++}
console.log('PASS q',q.map(String).join('/'),'selector',tau.map(String).join('/'),count);
}
for(const q of [[1n,2n],[2n,1n],[3n,1n],[5n,3n],[7n,2n],[17n,1n],[1n,17n],[101n,100n]])run(q);
