// Exact Z[i,sqrt3] checks of the virtual orbit projection and tetra Bargmann obstruction.
const ck=(b,m)=>{if(!b)throw Error(m)};
const z=(a=0,b=0,c=0,d=0)=>[BigInt(a),BigInt(b),BigInt(c),BigInt(d)];
const add=(x,y)=>x.map((v,i)=>v+y[i]), neg=x=>x.map(v=>-v), sub=(x,y)=>add(x,neg(y)), conj=x=>[x[0],-x[1],x[2],-x[3]], scale=(x,k)=>x.map(v=>v*BigInt(k));
function mul(x,y){let r=z();for(let a=0;a<4;a++)for(let b=0;b<4;b++)r[a^b]+=x[a]*y[b]*((a&1)&&(b&1)?-1n:1n)*((a&2)&&(b&2)?3n:1n);return r}
const eq=(x,y)=>x.every((v,i)=>v===y[i]),norm=x=>mul(x,conj(x)),corr=(x,y)=>x.reduce((s,v,i)=>add(s,mul(v,conj(y[(i+1)%3]))),z());
const mod=x=>((x%3)+3)%3, roots=[z(2),z(-1,0,0,1),z(-1,0,0,-1)]; // twice omega
const qadd=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])],qsub=(x,y)=>[sub(x[0],y[0]),sub(x[1],y[1])],qstar=x=>[conj(x[0]),neg(x[1])],qmul=(x,y)=>[sub(mul(x[0],y[0]),mul(x[1],conj(y[1]))),add(mul(x[0],y[1]),mul(x[1],conj(y[0])))],qnorm=x=>add(norm(x[0]),norm(x[1])),qeq=(x,y)=>eq(x[0],y[0])&&eq(x[1],y[1]);
let rootChecks=0,massChecks=0,packets=0,virtualPackets=0;
for(let e of [1,2])for(let j=0;j<3;j++){
 let a=norm(sub(roots[mod(j)],roots[mod(2*j)])),b=norm(sub(roots[mod(e-j)],roots[mod(2*(e-j))]));
 ck(eq(a,z(j===0?0:12))&&eq(b,z(j===e?0:12)),"root norms");rootChecks++;
 for(let N=2;N<=40;N++)for(let C=1;C<N;C++){
   // projection numerator scaled by 24N (actual squared norm: numerator/(24N)).
   let numer=add(scale(a,C),scale(b,N-C));
   if(j===mod(-e))ck(eq(numer,z(12*N)),"half projection");
   else ck(eq(numer,z(12*(j===0?N-C:C))),"other packet projection");
   massChecks++;
 }
}
// Literal positive nonconstant repeated row arrays scaled by 4. b gets the independent cubic character e.
let a=[z(-1,3),z(2),z(2)],b=[z(0,0,-1,-1),z(0,0,2),z(0,0,2)];
for(let i=0;i<3;i++)ck(eq(add(norm(a[i]),norm(b[i])),z(16)),"row unit");
ck(eq(corr(a,a),z())&&eq(corr(b,b),z()),"both flat");
for(let e of [1,2])for(let j=0;j<3;j++){
 let v=a.map((x,i)=>[mul(x,roots[mod(i*j)]),mul(b[i],roots[mod(i*(e-j))])]); // actual scaled 8 sqrt3
 let Tv=[v[0],v[2],v[1]];
 ck(eq(v.reduce((s,x)=>add(s,qnorm(x)),z()),z(192)),"unit packet norm");
 let overlap=v.reduce((s,x,i)=>qadd(s,qmul(qstar(x),Tv[i])),[z(),z()]);
 let diff=qnorm(qsub(v[1],v[2]));
 let xi=add(mul(conj(scale(a[1],2)),scale(a[2],2)),mul(mul(b[1],roots[e]),conj(mul(b[2],roots[mod(2*e)]))));let xrot=mul(xi,roots[j]);ck(eq(diff,sub(z(128),[xrot[0],0n,xrot[2],0n])),"literal xi projection");
 if(j===mod(-e)){ck(eq(diff,z(192)),"literal minus half");ck(qeq(overlap,[z(),z()]),"T packet orthogonal");virtualPackets++;}
 packets++;
}
// Four tetrahedral Bloch rays. Projectors are scaled by 6.
const signs=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]];
let P=signs.map(([x,y,t])=>[[z(3,0,t),z(0,0,x,-y)],[z(0,0,x,y),z(3,0,-t)]]);
const mm=(a,b)=>[[0,1],[0,1]].map((row,i)=>row.map(j=>add(mul(a[i][0],b[0][j]),mul(a[i][1],b[1][j]))));
const tr=a=>add(a[0][0],a[1][1]);
let projChecks=0,gramChecks=0,bargmannChecks=0;
for(let i=0;i<4;i++){
 let sq=mm(P[i],P[i]);for(let r=0;r<2;r++)for(let c=0;c<2;c++)ck(eq(sq[r][c],scale(P[i][r][c],6)),"rank-one projector");
 ck(eq(tr(P[i]),z(6)),"trace1");projChecks++;
 for(let j=0;j<4;j++)if(j!==i){
  ck(eq(tr(mm(P[i],P[j])),z(12)),"pair mass1/3");gramChecks++;
  for(let k=0;k<4;k++)if(k!==i&&k!==j){
   let B=tr(mm(mm(P[i],P[j]),P[k])); // scaled by216
   ck(B[0]===0n&&B[2]===0n,"Bargmann pure imaginary");
   ck(eq(norm(B),z(1728)),"Bargmann modulus²=1/27");
   bargmannChecks++;
  }
 }
}
// The product of 3 nonzero imaginary ratios cannot be real.
for(let a of [-1,1])for(let b of [-1,1])for(let c of [-1,1]){let p=mul(mul(z(0,a),z(0,b)),z(0,c));ck(p[0]===0n&&p[1]!==0n,"ratio triangle contradiction")}
// Exact fixed-plus extremal projector and barycentric half-plane criterion.
let I6=[[z(6),z()],[z(),z(6)]],Pplus=I6.map((row,i)=>row.map((v,j)=>sub(v,P[3][i][j])));let plusChecks=0,barycentricChecks=0;
for(let i=0;i<3;i++){ck(eq(tr(mm(Pplus,P[i])),z(24)),"normalized plus overlap 2/3");plusChecks++;}
for(let i=0;i<2;i++)for(let j=0;j<2;j++){let sum=P.reduce((s,p)=>add(s,sub(scale(p[i][j],2),I6[i][j])),z());ck(eq(sum,z()),"four tetra traceless sum");}
for(let N=1;N<=30;N++)for(let a=-N;a<=2*N;a++)for(let b=-N;b<=2*N;b++){let bs=[a,b,N-a-b],xi=bs.reduce((s,v,j)=>add(s,scale(roots[j],v)),z()),interior=true;for(let j=0;j<3;j++){let n=mul(xi,roots[j]);ck(n[2]===0n&&n[0]===BigInt(6*bs[mod(-j)]-2*N),"xi barycentric exact");interior=interior&&(n[0]>BigInt(-2*N));ck(BigInt(4*N)-n[0]===BigInt(6*(N-bs[mod(-j)])),"ell barycentric");}ck(interior===bs.every(x=>x>0),"strict triangle");barycentricChecks++;}
console.log(JSON.stringify({rootChecks,massChecks,packets,virtualPackets,projChecks,gramChecks,bargmannChecks,ratioSignChecks:8,plusChecks,barycentricChecks}));
