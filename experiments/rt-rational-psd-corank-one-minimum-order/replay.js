const ck=x=>{if(!x)throw Error("assert")},dot=(a,b)=>a.reduce((x,y,i)=>x+y*b[i],0n),trace=(a,b)=>a.reduce((s,r,i)=>s+r.reduce((t,x,j)=>t+x*b[j][i],0n),0n),outer=v=>v.map(x=>v.map(y=>x*y)),sum=(a,b)=>a.map((r,i)=>r.map((x,j)=>x+b[i][j])),z=n=>Array.from({length:n},()=>Array(n).fill(0n)),eye=(n,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)),vec=a=>a.map(BigInt),gram=(vs,n)=>vs.reduce((a,v)=>sum(a,outer(v)),z(n));
let u=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]].map(vec),AA=u.map(v=>z(3).map((r,i)=>r.map((_,j)=>3n*BigInt(i===j)-v[i]*v[j]))),BB=u.map(outer),M=AA.map(a=>BB.map(b=>trace(a,b)));
ck(M.every((r,i)=>r.every((x,j)=>x===8n*BigInt(i!==j))));
let A=[...Array.from({length:3},(_,i)=>outer(eye(3,i))),outer([1n,1n,1n])],B=Array.from({length:4},(_,k)=>z(3).map((r,i)=>r.map((_,j)=>i===k||j===k?0n:i===j?8n:-4n)));
for(let i=0;i<4;i++)for(let j=0;j<4;j++){ck(trace(A[i],B[j])===M[i][j]);let b=B[j];for(let x=0;x<3;x++)for(let y=x+1;y<3;y++)ck(b[x][x]*b[y][y]>=b[x][y]**2n);ck(b.every((r,k)=>r[k]>=0n));ck(b.reduce((s,r)=>s+r.reduce((t,a)=>t+a,0n),0n)===(j===3?0n:8n))}
const scale=[2n,3n,5n,7n];let As=A.map((a,i)=>a.map(r=>r.map(t=>t*scale[i])));for(let i=0;i<4;i++)for(let j=0;j<4;j++){ck(trace(As[i],B[j])===scale[i]*M[i][j]); // square-rational c_i^2=1/scale_i; every nonzero squared length is exactly 8.
ck(trace(As[i],B[j])%scale[i]===0n&&trace(As[i],B[j])/scale[i]===M[i][j])}
const q=(a,b=0)=>[BigInt(a),BigInt(b)],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],mul=(a,b)=>[a[0]*b[0]+2n*a[1]*b[1],a[0]*b[1]+a[1]*b[0]],qdot=(a,b)=>a.reduce((s,x,i)=>add(s,mul(x,b[i])),q(0));
const U=[[q(1),q(0),q(0)],[q(0),q(1),q(0)],[q(1,1),q(-1,-1),q(1)],[q(0),q(0),q(1)],[q(-1),q(0),q(1)]],V=[[q(1),q(1),q(0)],[q(1),q(0,1),q(1)],[q(0),q(0),q(1)],[q(0),q(1),q(1)],[q(1),q(0),q(-1)]],M5=[[1,1,0,0,1],[1,2,0,1,0],[0,0,1,2,2],[0,1,1,1,1],[1,0,1,1,4]].map(vec);
for(let i=0;i<5;i++)for(let j=0;j<5;j++){let a=qdot(U[i],V[j]),b=mul(a,a);ck(b[0]===M5[i][j]&&b[1]===0n)}
let C=[[[1,0,0,0]],[[0,1,0,0],[0,0,1,0]],[[1,-1,0,0],[0,0,-1,1]],[[0,0,0,1]],[[-1,0,0,1]]].map(vs=>gram(vs.map(vec),4)),D=[[[1,1,0,0]],[[1,1,1,1]],[[0,0,0,1]],[[0,1,0,1]],[[1,0,0,-1]]].map(vs=>gram(vs.map(vec),4));
for(let i=0;i<5;i++)for(let j=0;j<5;j++)ck(trace(C[i],D[j])===M5[i][j]);
function det(A){if(!A.length)return 1n;return A[0].reduce((s,x,j)=>s+(j%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n)}
ck(det(M5.slice(0,4).map(r=>r.slice(0,4)))===-2n);ck(M5[0][0]*M5[1][1]===2n*M5[0][1]*M5[1][0]);
let panels=0,entries=0;for(let r=3;r<=10;r++){let t=r-3,n=r+1,m=r+2;let pad=a=>z(n).map((row,i)=>row.map((_,j)=>i<4&&j<4?a[i][j]:0n)),AA=C.map(pad),BB=D.map(pad);for(let k=0;k<t;k++){AA.push(outer(eye(n,4+k)));BB.push(outer(eye(n,4+k)))}ck(AA.length===m&&BB.length===m);for(let i=0;i<m;i++)for(let j=0;j<m;j++){ck(trace(AA[i],BB[j])===(i<5&&j<5?M5[i][j]:BigInt(i>=5&&i===j)));entries++}panels++}
console.log("PASS unanchored",16,"anchor",16,"radical row scales",16,"five witness",25,25,"sharp padded",panels,entries);
