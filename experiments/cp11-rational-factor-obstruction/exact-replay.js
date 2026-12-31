
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a}
class F { constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}
add(x){return new F(this.n*x.d+x.n*this.d,this.d*x.d)} neg(){return new F(-this.n,this.d)} sub(x){return this.add(x.neg())} mul(x){return new F(this.n*x.n,this.d*x.d)} div(x){return new F(this.n*x.d,this.d*x.n)} sign(){return this.n<0n?-1:this.n>0n?1:0} eq(x){return this.n===x.n&&this.d===x.d} str(){return this.d===1n?String(this.n):this.n+"/"+this.d}}
const f=(n,d=1)=>new F(n,d), d=f(3,16);
class Q { constructor(a,b=f(0)){this.a=a;this.b=b} add(x){return new Q(this.a.add(x.a),this.b.add(x.b))} neg(){return new Q(this.a.neg(),this.b.neg())} sub(x){return this.add(x.neg())} mul(x){return new Q(this.a.mul(x.a).add(this.b.mul(x.b).mul(d)),this.a.mul(x.b).add(this.b.mul(x.a)))} div(x){const n=x.a.mul(x.a).sub(d.mul(x.b.mul(x.b)));if(!n.sign())throw Error("zero norm");return this.mul(new Q(x.a.div(n),x.b.neg().div(n)))} eq(x){return this.a.eq(x.a)&&this.b.eq(x.b)} sign(){const a=this.a.sign(),b=this.b.sign();if(!a)return b;if(!b||a===b)return a;const cmp=this.a.mul(this.a).sub(d.mul(this.b.mul(this.b))).sign();return a*cmp} str(){return this.a.str()+" + ("+this.b.str()+")t"}}
const R=(n,d=1)=>new Q(f(n,d)),t=new Q(f(0),f(1)),zero=()=>R(0);
const assert=(q,msg)=>{if(!q)throw Error(msg)};
const Z=(n,m)=>Array.from({length:n},()=>Array.from({length:m},zero)), T=A=>A[0].map((_,i)=>A.map(x=>x[i])), prod=(A,B)=>A.map(r=>T(B).map(c=>r.reduce((s,x,i)=>s.add(x.mul(c[i])),zero()))) , sub=(A,B)=>A.map((r,i)=>r.map((x,j)=>x.sub(B[i][j]))), add=(A,B)=>A.map((r,i)=>r.map((x,j)=>x.add(B[i][j]))), scale=(A,z)=>A.map(r=>r.map(x=>x.mul(z))), eq=(A,B)=>A.every((r,i)=>r.every((x,j)=>x.eq(B[i][j]))), outer=v=>prod(v.map(x=>[x]),[v]), diag=(a,b)=>[[a,R(0)],[R(0),b]], det=A=>A[0][0].mul(A[1][1]).sub(A[0][1].mul(A[1][0]));
const ws=[[1,1,0],[0,0,1],[-1,1,0],[0,0,-1],[0,-2,0],[0,0,0]];
const genZ=j=>Array.from({length:6},(_,i)=>R(Number(i===j||i===(j+1)%6)));
const p=(j,s)=>R(1).add(s.mul(R((-1)**j))).div(R(6));
const Cplus=diag(R(1).add(t).div(R(3)),R(1).add(t)), Cminus=diag(R(1).sub(t).div(R(3)),R(1).add(t).div(R(3)));
const M=[[R(1,3),R(-1,4)],[R(-1,4),R(1)]],c=[[R(1,4)],[R(1,4)]];
const invD=D=>diag(R(1).div(D[0][0]),R(1).div(D[1][1]));
const CpI=invD(Cplus),CmI=invD(Cminus);
const S=sub(M,prod(prod(M,CpI),M));
assert(S[0][0].sign()>0&&S[0][1].sign()>0&&S[1][1].sign()>0&&det(S).sign()===0,"residual");
let G=Z(11,11),atoms=[];
for(let sgn of [+1,-1])for(let j=0;j<6;j++){
const [v,u,w]=ws[j]; const yPlus=prod(prod(M,CpI),[[R(v)],[R(u)]]).flat(),yMinus=prod(prod(T(c),CmI),[[R(v)],[R(w)]]).flat();
const vct=[R(Number(sgn===1)),R(Number(sgn===-1)),...genZ(j),...(sgn===1?yPlus.map(x=>x.add(R(10))):[R(0),R(0)]),...(sgn===-1?yMinus.map(x=>x.add(R(10))):[R(0)])];
const wt=p(j,t.mul(R(sgn))).div(R(2));assert(wt.sign()>0&&vct.every(x=>x.sign()>=0),"atom positivity");atoms.push([wt,vct]);G=add(G,scale(outer(vct),wt));
}
const plusAtom=[...Array.from({length:8},zero),R(1),S[1][0].div(S[0][0]),R(0)],plusWeight=S[0][0].div(R(2));
G=add(G,scale(outer(plusAtom),plusWeight));atoms.push([plusWeight,plusAtom]);
const expected=[
[312,0,104,104,104,104,104,104,3120,3120,0],
[0,312,104,104,104,104,104,104,0,0,3120],
[104,104,208,104,0,0,0,104,1079,1053,1079],
[104,104,104,208,104,0,0,0,1079,1053,1118],
[104,104,0,104,208,104,0,0,975,1131,1040],
[104,104,0,0,104,208,104,0,975,1131,962],
[104,104,0,0,0,104,208,104,1066,936,1001],
[104,104,104,0,0,0,104,208,1066,936,1040],
[3120,0,1079,1079,975,975,1066,1066,31304,31122,0],
[3120,0,1053,1053,1131,1131,936,936,31122,31512,0],
[0,3120,1079,1118,1040,962,1001,1040,0,0,31344]];
const actual=scale(G,R(624));
for(let i=0;i<11;i++)for(let j=0;j<11;j++){assert(actual[i][j].eq(R(expected[i][j])),"matrix "+i+","+j+" "+actual[i][j].str())}
let A=expected.map(r=>r.map(x=>f(x))),rank=0;
for(let j=0;j<11;j++){const i=A.findIndex((r,i)=>i>=rank&&r[j].sign());if(i<0)continue;[A[i],A[rank]]=[A[rank],A[i]];const piv=A[rank][j];A[rank]=A[rank].map(x=>x.div(piv));for(let i=rank+1;i<11;i++){const a=A[i][j];A[i]=A[i].map((x,k)=>x.sub(a.mul(A[rank][k])))}rank++}
assert(rank===9,"rank");
const tr=expected.reduce((s,r,i)=>s+r[i],0);assert(tr===96032,"trace");
const dot=(r,c)=>r.reduce((s,x,i)=>s.add(x.mul(c[i])),zero());
const solveContrast=col=>{let a=[R(0)];for(let j=0;j<5;j++)a.push(R(ws[j][col]).sub(a[j]));for(let j=0;j<6;j++)assert(dot(a,genZ(j)).eq(R(ws[j][col])),"linear contrast");return [...Array(2).fill(R(0)),...a,...Array(3).fill(R(0))]};
const v=solveContrast(0),u=solveContrast(1),w=solveContrast(2);
const unit=i=>Array.from({length:11},(_,j)=>R(Number(i===j)));
const subVec=(a,b)=>a.map((x,i)=>x.sub(b[i])),mulVec=(a,b)=>a.map(x=>x.mul(b));
const Xp=[subVec(unit(8),mulVec(unit(0),R(10))),subVec(unit(9),mulVec(unit(0),R(10)))],Xm=[subVec(unit(10),mulVec(unit(1),R(10)))];
const linear=(U,V)=>prod(prod(U,G),T(V));
assert(eq(scale(linear(Xp,Xp),R(2)),M),"plus moment XX");
assert(eq(scale(linear([v,u],Xp),R(2)),M),"plus moment WX");
assert(eq(scale(linear([v,w],Xm),R(2)),c),"minus WX");
assert(eq(scale(linear(Xm,Xm),R(2)),[[R(6,13)]]),"minus XX");
const plusMargin=sub(Cplus,M);assert(det(plusMargin).sign()===0,"lower rank1");assert(prod(prod(T(c),CmI),c)[0][0].eq(R(6,13)),"upper endpoint");
let parity=Array.from({length:2},(_,k)=>Array.from({length:11},(_,i)=>(i<=1?R(-1):i>=2&&i<=7&&((i-2)%2===k)?R(1):R(0))));
for(let a of parity)assert(linear([a],[a])[0][0].sign()===0,"parity null");
const J=Array.from({length:6},(_,j)=>R(1).div(p(j,t))).reduce((x,y)=>x.add(y),R(0));assert(J.eq(R(36).div(R(1).sub(t.mul(t)))),"J");
for(let i=0;i<2;i++)for(let j=0;j<6;j++)assert(S[i][i].div(J).div(p(j,t).mul(p(j,t))).sub(R(4)).sign()<0,"small 12-width perturbation");

const a11=S[0][0].div(J), sheet=new Q(a11.a,a11.b.neg());
assert(a11.eq(t.mul(R(19)).sub(R(6)).div(R(1728))),"K-width exact coefficient");
assert(a11.sign()>0&&sheet.sign()<0,"negative conjugate");
const sums=Array.from({length:2},(_,k)=>Array.from({length:3},(_,c)=>ws.filter((r,j)=>j%2===k).reduce((s,r)=>s+r[c],0)));
assert(sums.flat().every(x=>x===0),"parity contrast sums");
const weightedCov=(indices,sgn)=>ws.reduce((A,row,j)=>add(A,scale(outer(indices.map(i=>R(row[i]))),p(j,t.mul(R(sgn))))),Z(2,2));
assert(eq(weightedCov([0,1],1),Cplus),"Cplus conditional");
assert(eq(weightedCov([0,2],-1),Cminus),"Cminus conditional");
for(let i=0;i<6;i++){assert(G[0][i+2].eq(R(1,6))&&G[1][i+2].eq(R(1,6)),"event vertex moments");assert(G[i+2][(i+1)%6+2].eq(R(1,6)),"edge pair mass")}
console.log({status:"PASS",rank,tr,entries:121,atoms:atoms.length,parityNull:true,plusMoment:true,minusMoment:true,plusResidual:S.map(r=>r.map(x=>x.str())),J:J.str(),cp12PerturbationControls:12,weighted12Coefficient:a11.str(),conjugateNegative:true,conditionalCovariances:true,eventVertexMoments:12,edgePairMasses:6});
