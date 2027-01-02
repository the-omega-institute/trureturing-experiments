'use strict';
const assert=b=>{if(!b)throw Error('assertion')},abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{assert(b!==0n);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],sq=x=>mul(x,x),S=x=>x.reduce(add,F(0n));
const qa=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])],qm=(x,y)=>[add(mul(x[0],y[0]),mul(F(2n),mul(x[1],y[1]))),add(mul(x[0],y[1]),mul(x[1],y[0]))],Q=x=>[x,F(0n)];
function sign(x){let [a,b]=x;if(a[0]===0n)return b[0]<0n?-1:b[0]>0n?1:0;if(b[0]===0n)return a[0]<0n?-1:1;if((a[0]>0n)===(b[0]>0n))return a[0]>0n?1:-1;let k=sub(sq(a),mul(F(2n),sq(b)));assert(k[0]!==0n);return k[0]>0n?(a[0]>0n?1:-1):(b[0]>0n?1:-1)}
const dot=(a,b)=>S(a.map((x,i)=>mul(x,b[i]))),tr=a=>a[0].map((_,i)=>a.map(r=>r[i])),mm=(a,b)=>a.map(r=>tr(b).map(c=>dot(r,c))),sc=(A,t)=>A.map(r=>r.map(x=>mul(x,t))),plus=(A,B)=>A.map((r,i)=>r.map((x,j)=>add(x,B[i][j])));
const M=A=>A.map(r=>r.map(x=>F(BigInt(x)))),ID=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>F(i===j?1n:0n))),vert=(A,B)=>A.concat(B);
const same=(A,B)=>{for(let i=0;i<A.length;i++)for(let j=0;j<A[0].length;j++)assert(eq(A[i][j],B[i][j]))};
let count={norm:0,gram:0,minor:0,zero:0,psd:0,classes:0};
const I=ID(4),G=M([[0,0,-1,0],[0,0,0,-1],[1,0,0,0],[0,1,0,0]]),H=M([[0,-1,0,0],[1,0,0,0],[0,0,0,1],[0,0,-1,0]]);
const U=sc(plus(plus(I,G),H),F(1n,3n));
const A=sc(plus(plus(sc(I,F(-1n)),sc(G,F(-1n))),sc(H,F(-1n))),F(1n,2n));
const B=sc(plus(plus(sc(I,F(-2n)),sc(G,F(-1n))),sc(H,F(-1n))),F(1n,2n));
for(const [X,q] of [[U,F(1n,3n)],[A,F(3n,4n)],[B,F(3n,2n)]]){same(mm(tr(X),X),sc(I,q));count.norm+=16;}
const R=mm(A,tr(B));same(mm(tr(R),R),sc(I,F(9n,8n)));count.norm+=16;
const Ucol=vert(vert(U,U),U),Vcol=vert(vert(mm(U,A),sc(mm(U,A),F(-1n))),mm(U,B));
same(mm(tr(Ucol),Ucol),I);same(mm(tr(Vcol),Vcol),I);
const P=mm(Ucol,tr(Ucol)),W=mm(Vcol,tr(Vcol)),axes=Array.from({length:3},(_,k)=>ID(12).map((r,i)=>Math.floor(i/4)===k?r:r.map(()=>F(0n))));
const anchors=axes.concat([P,W]);
const specs=[[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0],[0,0,0,0,1],[0,0,0,1,1],[1,1,1,-1,0],[1,1,1,0,-1],[1,1,1,1,0]].map(r=>r.map(x=>F(BigInt(x))));
specs.push([F(1n,2n),F(1n,2n),F(1n),F(-3n,8n),F(-3n,5n)]);
const labs=specs.map(c=>c.reduce((X,t,i)=>plus(X,sc(anchors[i],t)),sc(ID(12),F(0n))));
const pdiag=[F(1n,3n),F(1n,3n),F(1n,3n)],wdiag=[F(1n,4n),F(1n,4n),F(1n,2n)];
const base=Array.from({length:5},()=>Array(5).fill(F(0n)));
for(let i=0;i<3;i++){base[i][i]=F(1n);base[i][3]=base[3][i]=pdiag[i];base[i][4]=base[4][i]=wdiag[i];}
base[3][3]=base[4][4]=F(1n);base[3][4]=base[4][3]=F(1n,6n);
for(let i=0;i<labs.length;i++)for(let j=0;j<labs.length;j++){
 const trace=S(mm(labs[i],labs[j]).map((r,k)=>r[k]));
 assert(eq(trace,mul(F(4n),dot(specs[i],base.map(r=>dot(r,specs[j]))))));count.gram++;
}
function PSD(X){let M=X.map(r=>r.slice());while(M.length){let p=M[0][0];assert(p[0]>=0n);
 if(p[0]===0n){assert(M[0].every(x=>x[0]===0n));M=M.slice(1).map(r=>r.slice(1));continue}
 M=M.slice(1).map((r,i)=>r.slice(1).map((x,j)=>sub(x,div(mul(r[0],M[0][j+1]),p))));}count.psd++;
}
labs.forEach(PSD);
const aff=(x,y=F(0n))=>[x,y],as=(x,y)=>[sub(x[0],y[0]),sub(x[1],y[1])],asc=(x,k)=>x.map(z=>mul(z,k));
const p=F(1n,3n),rho2=F(9n,8n),rho=[F(0n),F(3n,4n)],kappa=F(-1n);
for(let l=0;l<specs.length;l++){
 const c=specs[l],alpha=c[3],beta=c[4],diag=c.slice(0,3).map((x,i)=>add(x,add(mul(alpha,pdiag[i]),mul(beta,wdiag[i]))));
 const e12=mul(p,sub(alpha,mul(beta,F(3n,4n))));
 function norms(k){const a=add(sq(alpha),mul(sq(mul(beta,k)),rho2));const b=mul(F(2n),mul(mul(alpha,beta),k));return aff(mul(sq(p),a),mul(sq(p),b));}
 const e13=norms(F(1n)),e23=norms(kappa);
 const cycleScale=mul(F(2n),mul(sq(p),e12)),cycleConst=add(sq(alpha),mul(kappa,mul(sq(beta),rho2))),cycleLin=mul(mul(alpha,beta),add(F(1n),kappa));
 const cyc=aff(mul(cycleScale,cycleConst),mul(cycleScale,cycleLin));
 let minors=diag.map(x=>aff(x));
 minors.push(aff(sub(mul(diag[0],diag[1]),sq(e12))),as(aff(mul(diag[0],diag[2])),e13),as(aff(mul(diag[1],diag[2])),e23));
 let determinant=aff(mul(mul(diag[0],diag[1]),diag[2]));
 determinant=as(determinant,asc(e23,diag[0]));determinant=as(determinant,asc(e13,diag[1]));determinant=as(determinant,aff(mul(diag[2],sq(e12))));
 determinant=[add(determinant[0],cyc[0]),add(determinant[1],cyc[1])];
 minors.push(determinant);
 for(const v of minors){let actual=qa(Q(v[0]),qm(Q(v[1]),rho)),s=sign(actual);assert(s>=0);count.minor++;if(s===0){assert(v[0][0]===0n&&v[1][0]===0n);count.zero++;}}
}
for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++)if(a!==b&&a!==c&&b!==c){let z=[a^b,a^c,b^c];assert(z.every(x=>x!==0)&&new Set(z).size===3);count.classes++;}
console.log('PASS',count);
