"use strict";
// Exact finite-field replay of unequal axial resultant and literal formulas.
const p=1009,mod=x=>((x%p)+p)%p;
let assertions=0,rawPanels=0,closurePanels=0;
function ck(x){if(!x)throw Error("assertion "+assertions);assertions++}
function inv(x){x=mod(x);if(!x)throw Error("zero");for(let y=1;y<p;y++)if(mod(x*y)===1)return y;throw Error("not prime")}
function add(a,b){let n=Math.max(a.length,b.length);return Array.from({length:n},(_,j)=>mod((a[j]||0)+(b[j]||0)))}
function scale(a,k){return a.map(x=>mod(x*k))}
function mul(a,b){let c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=mod(c[i+j]+a[i]*b[j]);return c}
function sq(a){return mul(a,a)}
function sum(...a){return a.reduce(add,[0])}
function determinant(m){m=m.map(x=>x.slice());let d=1;for(let j=0;j<m.length;j++){let k=j;while(k<m.length&&!m[k][j])k++;if(k===m.length)return 0;if(k!==j){[m[j],m[k]]=[m[k],m[j]];d=mod(-d)}const v=m[j][j];d=mod(d*v);const vi=inv(v);for(let i=j+1;i<m.length;i++){let c=mod(m[i][j]*vi);for(let q=j;q<m.length;q++)m[i][q]=mod(m[i][q]-c*m[j][q])}}return d}
function syl(f,g){let m=Array.from({length:8},()=>Array(8).fill(0));for(let i=0;i<4;i++)for(let j=0;j<5;j++){m[i][i+j]=f[4-j];m[4+i][i+j]=g[4-j]}return determinant(m)}
function forms(A,B,C,D,e,equal){
 let pa=[0,mod(-D)],qa=[mod(-C),0],pb=[B,0],qb=[0,A];
 function rot(a,b){return[scale(add(scale(a,-1),scale(b,-e)),inv(2)),scale(add(scale(a,e),scale(b,-1)),inv(2))]}
 if(equal)[pb,qb]=rot(pb,qb);else[pa,qa]=rot(pa,qa);
 let M=[scale(pa,B),scale(qa,A),scale(qb,C),scale(pb,D)];
 let T=add(mul(M[0],M[3]),scale(mul(M[1],M[2]),-1));
 let NP=add(scale(M[3],A*B),scale(M[1],-C*D)),NQ=add(scale(M[0],C*D),scale(M[2],-A*B));
 let K=sum(mul(add(scale(pa,A),scale(qb,D)),NP),mul(add(scale(qa,B),scale(pb,C)),NQ));
 let F=sum(mul(add(sq(NP),sq(NQ)),[1,0,1]),scale(sq(T),-2),scale(mul(T,K),-2));
 let J=sum(scale(mul(pa,NP),A),scale(mul(qa,NQ),B));
 let G=sum(scale(sq(T),A*A+B*B),scale(mul(add(scale(sq(NP),B*B),scale(sq(NQ),A*A)),[1,0,1]),-1),scale(mul(T,J),2));
 return {F,G,T,NP,NQ,pa,qa,pb,qb,M};
}
let coefficients=[63,33,56,16].map(k=>mod(k*inv(65)));
let expected=[[428,232,151,519,933,339,727,58,201,742,119],[428,777,151,490,933,339,282,58,808,742,119],
[194,64,956,331,183,948,698,406,95,853,206],[194,945,956,678,183,948,311,406,914,853,206]];
let receipts=[];for(let equal of [true,false])for(let e of [149,860]){
 ck(mod(e*e)===3);let {F,G}=forms(...coefficients,e,equal);ck(F.length===5&&G.length===5&&F[4]!==0&&G[4]!==0);
 let row=[...F.slice().reverse(),...G.slice().reverse(),syl(F,G)];let ex=expected[receipts.length];ck(row.every((v,j)=>v===ex[j]));ck(row[10]!==0);receipts.push(row);
}
function cm([a,b],[c,d]){return[mod(a*c-b*d),mod(a*d+b*c)]}
function ca(a,b){return a.map((x,j)=>mod(x+b[j]))}
function cn(a){return a.map(x=>mod(-x))}
function cj([a,b]){return[a,mod(-b)]}
function qm([a,b],[c,d]){return[ca(cm(a,c),cn(cm(b,cj(d)))),ca(cm(a,d),cm(b,cj(c)))]}
function qj([a,b]){return[cj(a),cn(b)]}
function unit(k){let d=mod(1+k*k);if(!d)return null;return[mod((1-k*k)*inv(d)),mod(2*k*inv(d))]}
function eq(a,b){return JSON.stringify(a)===JSON.stringify(b)}
function ev(a,u,v){return a.reduce((z,x,j)=>mod(z+x*modpow(u,a.length-1-j)*modpow(v,j)),0)}
function modpow(a,e){let b=1;for(let i=0;i<e;i++)b=mod(b*a);return b}
function re(a,b){return cm(a,cj(b))[0]}
function cyc(a){return a.reduce((z,v,j)=>ca(z,cm(v,cj(a[(j+1)%3]))),[0,0])}
for(let l=1;l<=12;l++)for(let m=1;m<=12;m++){
 let R=unit(l),S=unit(m);if(!R||!S)continue;let [c1,s1]=R,[c2,s2]=S;
 let A=mod(c1*c2+s1*s2),B=mod(c1*c2-s1*s2),C=mod(s1*c2+c1*s2),D=mod(s1*c2-c1*s2);
 ck(mod(A*A+D*D)===1&&mod(B*B+C*C)===1);
 let r1=[[c1,0],[0,s1]],r2=[[c2,0],[0,s2]];
 for(let k=1;k<=12;k++){
 let uv=unit(k);if(!uv)continue;let [u,v]=uv;
 ck(eq(qm(qm(r1,[[u,v],[0,0]]),qj(r2)),[[mod(A*u),mod(B*v)],[mod(C*v),mod(D*u)]]));
 ck(eq(qm(qm(r1,[[0,0],[u,v]]),qj(r2)),[[mod(-D*v),mod(-C*u)],[mod(B*u),mod(A*v)]]));rawPanels++;
 let theta=unit(k+1),psi=unit(k+2);if(!theta||!psi)continue;
 let [c,s]=theta,[P,Q]=psi;let z1=cm(psi,theta),z2=cm(psi,cj(theta));
 for(let equal of [true,false])for(let e of [149,860]){
 let {F,G,T,NP,NQ,pa,qa,pb,qb,M}=forms(A,B,C,D,e,equal);
 [pa,qa,pb,qb]=[pa,qa,pb,qb].map(x=>ev(x,u,v));
 let alpha=[[pa,qa],...([z1,z2].map(([x,y])=>[mod(A*x),mod(B*y)]))];
 let beta=[[pb,qb],...([z1,z2].map(([x,y])=>[mod(C*y),mod(D*x)]))];
 let ac=cyc(alpha),bc=cyc(beta);
 let ia=mod(A*B*c-B*pa*P-A*qa*Q),ib=mod(-C*D*c+C*qb*P+D*pb*Q);
 let ra=mod((A*A+B*B)*c*c+(B*B-A*A)*Q*Q-B*B+2*c*(A*pa*P+B*qa*Q));
 let rb=mod((C*C+D*D)*c*c+(C*C-D*D)*Q*Q-C*C+2*c*(D*qb*P+C*pb*Q));
 ck(ac[1]===mod(2*s*ia));ck(bc[1]===mod(2*s*ib));ck(ac[0]===ra);ck(bc[0]===rb);
 let tv=ev(T,u,v),np=ev(NP,u,v),nq=ev(NQ,u,v),mm=M.map(x=>ev(x,u,v));
 ck(mod(mm[0]*np+mm[1]*nq)===mod(tv*A*B));ck(mod(mm[2]*np+mm[3]*nq)===mod(tv*C*D));
 if(!ia&&!ib&&c){ck(mod(tv*P)===mod(c*np));ck(mod(tv*Q)===mod(c*nq));if(!ra&&!rb){ck(ev(F,u,v)===0);ck(ev(G,u,v)===0)}}
 closurePanels++;
 }
 }
}
console.log(JSON.stringify({status:"PASS",assertions,rawPanels,closurePanels,receipts}));
