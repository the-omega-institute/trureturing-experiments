const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g}add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)}sub(x){return new Q(this.a*x.b-x.a*this.b,this.b*x.b)}mul(x){return new Q(this.a*x.a,this.b*x.b)}div(x){return new Q(this.a*x.b,this.b*x.a)}eq(x){return this.a===x.a&&this.b===x.b}lt(x){return this.a*x.b<x.a*this.b}}
const q=(a,b=1)=>new Q(a,b),Z=q(0),O=q(1),sum=a=>a.reduce((x,y)=>x.add(y),Z),le=(x,y)=>!y.lt(x),sq=x=>x.mul(x);let assertions=0,panels=0,mixed=0,actual=0,sink=0,psd=0;function ck(x){assertions++;if(!x)throw Error('assert '+assertions)}
let seed=716319;function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}
for(let k=2;k<=7;k++)for(let j0=0;j0<1600;j0++){
 let A=1+rnd()%4,B=2+rnd()%3,N=A+B,n=Array.from({length:N},()=>1+(rnd()>>>9)%(k+3)),r=n.map(x=>Math.min(x,k)),c=n.map((x,i)=>x*r[i]),g=n.map((_,i)=>+(i>=A)),idx=h=>g.map((v,i)=>v===h?i:-1).filter(i=>i>=0),C=[0,1].map(h=>idx(h).reduce((v,i)=>v+c[i],0)),R=[0,1].map(h=>Math.max(...idx(h).map(i=>r[i]))),E=[0,1].map(h=>q(k*C[h],R[h])),U=E[1].div(q(C[0])),V=E[0].div(q(C[1]));
 if(!idx(1).some(i=>r[i]<R[1])||!O.lt(U.mul(V)))continue;mixed++;
 let s=q(1,10*(C[0]+C[1]+k*n.reduce((a,b)=>a+b,0))),t0=O.sub(s),P=U.mul(O.add(s.div(q(2)))),X=P.sub(U.mul(t0)),Y=O.div(P).sub(t0.div(U)),gamma0=[q(C[0]).mul(s.add(X)),q(C[1]).mul(s.add(Y))];
 ck(Z.lt(X)&&Z.lt(Y)&&U.mul(U).mul(Y).lt(X));ck(gamma0.every(v=>Z.lt(v)&&le(v,O)));ck(P.mul(Y.add(t0.div(U))).eq(O));
 let cf=t0.mul(sq(P).div(sq(U)).sub(O)),a=gamma0[0].div(q(C[0])).sub(U.mul(cf)),d=gamma0[1].div(q(C[1])),W=sq(P).add(U);
 let pg=[U.div(W),sq(P).div(W)],qg=[O.div(O.add(U)),U.div(O.add(U))],p=n.map((_,i)=>pg[g[i]].mul(q(c[i],C[g[i]]))),qq=n.map((_,i)=>qg[g[i]].mul(q(c[i],C[g[i]]))),alpha=[qg[0].div(q(C[0])),qg[1].div(q(C[1]))],z2=U.mul(sq(P.add(O))).div(W.mul(O.add(U))),targetB=P.mul(P.add(O)).div(W);
 ck(sum(p).eq(O)&&sum(qq).eq(O));ck(alpha[0].eq(qg[1].div(E[1])));ck(t0.add(pg[0].mul(alpha[0]).mul(gamma0[0])).add(pg[1].mul(alpha[1]).mul(gamma0[1])).eq(z2));
 ck(t0.add(cf.mul(pg[0])).add(d.mul(pg[1])).eq(targetB));ck(t0.add(a.mul(pg[0])).eq(U.mul(P.add(O)).div(W)));
 let cost=n.map((_,i)=>n.map((_,j)=>q(i===j?c[i]:n[i]*k))),L=gamma0.map(x=>O.sub(x).div(s)),K=O.add(pg[0].mul(alpha[0]).mul(L[0])).add(pg[1].mul(alpha[1]).mul(L[1]));
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)ck(le(qq[i].div(cost[i][j]),alpha[g[j]]));
 // Feasible actual full matrix: retain half of each cap on diagonal, fill other half with any cross.
 let delta=s.mul(q(9,10)),t=t0.add(delta),gamma=gamma0.map((x,h)=>x.add(L[h].mul(delta))),m=Array.from({length:N},()=>Array.from({length:N},()=>Z));
 for(let j=0;j<N;j++){m[j][j]=gamma[g[j]].div(q(2));let i=(j+1+(rnd()%(N-1)))%N;m[i][j]=gamma[g[j]].div(q(2))}
 let harmonic=sum(n.map((_,i)=>q(c[i]).div(m[i][i])));ck(le(harmonic,O.div(O.sub(t))));actual++;
 let M=m.map((row,i)=>row.map((v,j)=>v.div(cost[i][j]))),D=n.map((_,i)=>t.add(sum(p.map((pj,j)=>pj.mul(M[i][j]))))),f=t.add(sum(D.map((di,i)=>qq[i].mul(di.sub(t))))).sub(z2),S=sum(p.map((pj,j)=>pj.mul(alpha[g[j]].mul(gamma[g[j]]).sub(sum(qq.map((qi,i)=>qi.mul(M[i][j])))))));
 ck(le(Z,S)&&le(Z,f));ck(S.add(f).eq(K.mul(delta)));ck(D.every(x=>le(x,q(2))));
 for(let l of idx(1).filter(i=>r[i]<R[1])){
  let Def=qg[1].mul(q(R[1]-r[l],k*C[1])),Ncross=sum(p.map((pj,j)=>j===l?Z:pj.mul(m[l][j])));
  ck(Z.lt(Def));ck(le(Def.mul(Ncross),S));sink++;
  ck(le(qq[l].mul(sq(D[l].sub(targetB))),f.mul(D[l].sub(p[l]))));psd++;
  let C1=O.add(pg[1].mul(L[1]).div(q(C[1]))).add(K.div(Def.mul(q(n[l]*k)))),C2sq=K.mul(q(2)).div(qq[l]),eta=pg[0].mul(cf),ex=eta.sub(C1.mul(delta));if(Z.lt(ex))ck(le(sq(ex),C2sq.mul(delta)));
  ck(le(D[l],t.add(pg[1].mul(gamma[1]).div(q(C[1]))).add(S.div(Def.mul(q(n[l]*k))))));
 }
 panels++;
}
ck(q(-38766,1000000).eq(q(266).mul(sq(q(943,1000))).sub(q(253).mul(q(943,1000))).add(q(2))));
ck(q(210176,1000000).eq(q(266).mul(sq(q(944,1000))).sub(q(253).mul(q(944,1000))).add(q(2))));
ck(q(51,20).lt(q(14).mul(q(943,1000)).sub(q(3)).div(q(4))));ck(sq(q(14).mul(q(944,1000)).sub(q(3)).div(q(4))).lt(q(15,2)));
ck(q(3,100).lt(q(943,1000).mul(sq(q(51,20)).div(q(25,4)).sub(O))));
ck(q(1,5000000).lt(q(3,12800)));ck(q(1,5000000).lt(q(9,35840000)));
text({panels,mixed,actual,sink,psd,assertions});
