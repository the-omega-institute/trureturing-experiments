// Exact Q(sqrt2) irrational determinant pencil, invariant tensor norm and field restriction.
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y){let z=x%y;x=y;y=z}return [a/x,b/x]};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),eq=(a,b)=>a[0]*b[1]===b[0]*a[1],sum=A=>A.reduce(add,Q(0));
const K=(a,b=0)=>[Q(a),Q(b)],ka=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])],kn=a=>[neg(a[0]),neg(a[1])],km=(a,b)=>[add(mul(a[0],b[0]),mul(Q(2),mul(a[1],b[1]))),add(mul(a[0],b[1]),mul(a[1],b[0]))],ks=A=>A.reduce(ka,K(0)),ke=(a,b)=>eq(a[0],b[0])&&eq(a[1],b[1]);
const mat=A=>A.map(r=>r.map(x=>K(x))),ma=(A,B)=>A.map((r,i)=>r.map((x,j)=>ka(x,B[i][j]))),ms=(A,c)=>A.map(r=>r.map(x=>km(x,c))),mm=(A,B)=>A.map(r=>B[0].map((_,j)=>ks(r.map((x,k)=>km(x,B[k][j]))))),tr=A=>ks(A.map((r,i)=>r[i]));
const E=[mat([[1,0,0],[0,-1,0],[0,0,0]]),mat([[1,0,0],[0,1,0],[0,0,-2]]),mat([[0,1,0],[1,0,0],[0,0,0]]),mat([[0,0,1],[0,0,0],[1,0,0]]),mat([[0,0,0],[0,0,1],[0,1,0]])],I=mat([[1,0,0],[0,1,0],[0,0,1]]);
let F=E.slice(),r=[Q(0),Q(1,2)];F[0]=ms(ma(E[0],E[3]),r);F[3]=ms(ma(ms(E[0],K(-1)),E[3]),r);const g=[2n,6n,2n,2n,2n];let checks=0;
for(let i=0;i<5;i++)for(let j=0;j<5;j++){if(!ke(tr(mm(F[i],F[j])),K(i===j?g[i]:0n)))throw Error("rational metric");checks++;}
function norm(B){let N=K(0),N0=Q(0),N1=Q(0),N01=Q(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)for(let k=0;k<5;k++){let D=km(tr(mm(mm(B[i],B[j]),B[k])),[Q(1,3),Q(0)]),w=Q(1,g[i]*g[j]*g[k]);N=ka(N,km(km(D,D),[w,Q(0)]));N0=add(N0,mul(w,mul(D[0],D[0])));N1=add(N1,mul(w,mul(D[1],D[1])));N01=add(N01,mul(w,mul(D[0],D[1])));}return {N,N0,N1,N01}}
let n=norm(E),m=norm(F);if(!ke(n.N,m.N)||m.N1[0]<=0n||m.N01[0]!==0n||!eq(add(m.N0,mul(Q(2),m.N1)),n.N[0]))throw Error("norm quadratic");
const X=[ms(I,K(10)),...F.map(A=>ma(ms(I,K(10)),A))];
// Both embeddings PSD because trace-zero perturbation squared norm ≤6, norm <3 <10.
const B=X.map(A=>{let L=Array.from({length:6},()=>Array.from({length:6},()=>Q(0)));for(let i=0;i<3;i++)for(let j=0;j<3;j++){let [a,b]=A[i][j];L[2*i][2*j]=a;L[2*i+1][2*j+1]=a;L[2*i][2*j+1]=mul(Q(2),b);L[2*i+1][2*j]=b;} // metric diag1,2
// rational Euclidean R columns: (one row for index even; two equal rows for odd). B=RLG^-1R^T.
let map=[0,1,1,2,3,3,4,5,5];return map.map(i=>map.map(j=>mul(L[i][j],Q(1,j%2?2:1))))});
function psd(A){A=A.map(row=>row.slice());for(let i=0;i<A.length;i++){for(let j=0;j<A.length;j++)if(!eq(A[i][j],A[j][i]))return false;let d=A[i][i];if(d[0]<0n)return false;if(d[0]===0n){if(A.slice(i+1).some(r=>r[i][0]!==0n))return false;continue;}let inv=Q(d[1],d[0]);for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++)A[j][k]=add(A[j][k],neg(mul(mul(A[j][i],A[i][k]),inv)));}return true;}for(let b of B){if(!psd(b))throw Error('PSD lift');checks++;}
for(let i=0;i<X.length;i++)for(let j=0;j<X.length;j++){let M=tr(mm(X[i],X[j]));if(M[1][0]!==0n)throw Error("Gram irrational");let V=sum(B[i].flatMap((row,a)=>row.map((x,b)=>mul(x,B[j][b][a]))));if(!eq(V,mul(Q(2),M[0])))throw Error("field Gram");checks++}
console.log("PASS",n.N[0].map(String),m.N0.map(String),m.N1.map(String),checks);
// Harmonic contraction and exact coefficient-level eikonal, all quartic monomials.
let polyChecks=0;for(let C of [E,F]){
 const D=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>Array.from({length:5},(_,k)=>km(tr(mm(mm(C[i],C[j]),C[k])),[Q(1,3),Q(0)]))));
 for(let i=0;i<5;i++){let v=ks(g.map((x,j)=>km(D[i][j][j],[Q(1,x),Q(0)])));if(!ke(v,K(0)))throw Error("harmonic");polyChecks++;}
 let LHS=new Map(),RHS=new Map(),key=A=>A.slice().sort((a,b)=>a-b).join(","),acc=(M,k,v)=>M.set(k,ka(M.get(k)||K(0),v));
 for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++)for(let d=0;d<5;d++)for(let e=0;e<5;e++)acc(LHS,key([b,c,d,e]),km(km(D[a][b][c],D[a][d][e]),[Q(9,g[a]),Q(0)]));
 for(let b=0;b<5;b++)for(let c=0;c<5;c++)acc(RHS,key([b,b,c,c]),[Q(g[b]*g[c],6),Q(0)]);
 if(LHS.size!==70)throw Error("quartic monomial count");
 for(let [k,v] of LHS){if(!ke(v,RHS.get(k)||K(0)))throw Error("eikonal "+k);polyChecks++;}
}
console.log("PASS harmonic/eikonal",polyChecks);
