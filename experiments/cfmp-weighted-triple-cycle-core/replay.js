const ok=(v,m)=>{if(!v)throw Error(m)};
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));
const seedSingle={"types":[3,3,4],"R":[[0,1,0,0,1,0],[1,0,1,0,0,1],[0,0,1,0,1,2],[0,0,1,0,1,2],[0,0,1,0,2,1]],"P":[[1,0,0,3,[3,2,0,1]],[0,0,0,1,[1,2,3,0]],[1,2,1,3,[1,2,3,0]],[0,2,2,1,[2,3,1,0]],[1,1,3,1,[3,1,2,0]],[2,0,4,0,[0,1,3,2]],[2,2,3,2,[1,0,2,3]],[2,3,3,3,[0,2,1,3]],[3,0,4,2,[2,3,1,0]],[4,1,4,3,[1,3,0,2]]]},seedMixed={"counts":[1,1,2],"R":[[0,1,0,0,1,0],[1,0,1,0,0,1],[0,0,1,1,2,1],[0,0,1,1,2,1],[0,0,2,0,1,2]],"P":[[1,0,0,3,[3,2,0,1]],[0,0,0,1,[1,2,3,0]],[1,2,1,3,[1,2,3,0]],[0,2,2,3,[0,1,3,2]],[1,1,3,3,[1,3,0,2]],[2,0,3,0,[0,3,2,1]],[2,1,3,1,[2,1,0,3]],[2,2,4,0,[3,2,0,1]],[3,2,4,2,[1,0,2,3]],[4,1,4,3,[1,3,0,2]]]};
function ds(n){let p=Array.from({length:n},(_,i)=>i),f=x=>p[x]===x?x:p[x]=f(p[x]);return [f,(x,y)=>p[f(x)]=f(y)]}
function incidence(R,P,verify=true){let n=R.length,[F,U]=ds(6*n),[G,V]=ds(12*n),[H,W]=ds(4*n),faces=new Set;for(let [t,a,u,b,p]of P){ok(p[a]===b&&p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2===1,"odd face");for(let k of [4*t+a,4*u+b]){ok(!faces.has(k),"face unique");faces.add(k)}for(let v=0;v<4;v++)if(v!==a){W(4*t+v,4*u+p[v]);for(let w=v+1;w<4;w++)if(w!==a){let i=idx(v,w),j=idx(p[v],p[w]);if(verify)ok(R[t][i]===R[u][j],"labels");U(6*t+i,6*u+j);let q=p[v]>p[w]?1:0;V(12*t+2*i,12*u+2*j+q);V(12*t+2*i+1,12*u+2*j+1-q)}}}return [F,G,H,faces]}
function closed(X,n,mask,lowCount,o,lbase){let R=Array.from({length:n},()=>X.R).flat(),P=[];for(let s=0;s<n;s++)for(let [i,[t,a,u,b,p]]of X.P.entries())P.push([5*s+t,a,5*((s+(mask>>i&1))%n)+u,b,p]);
let [F,G,H,faces]=incidence(R,P);let lowRoots=[...new Set(R.flat().map((x,i)=>x===2?i:-1).filter(i=>i>=0).map(F))];ok(lowRoots.length===lowCount,"lows");let rr=R.map((r,t)=>r.map((x,i)=>x<2?x:lbase+lowRoots.indexOf(F(6*t+i))));return {R:rr,P:P.map(([t,f,u,g,p])=>[t+o,f,u+o,g,p])}}


let A=closed(seedSingle,2,32,1,0,2),B=closed(seedMixed,6,609,2,A.R.length,3),R=[...A.R,...B.R.map(r=>r.map(x=>x<2?1-x:x))],P=[...A.P,...B.P];P[1]=[0,0,11,3,[3,0,1,2]];P[A.P.length+2]=[11,2,0,1,[3,0,1,2]];P[2]=[1,2,10,1,[3,0,1,2]];P[A.P.length+1]=[10,0,1,3,[3,0,1,2]];
let [F,G,H,faces]=incidence(R,P),deg=Array(5).fill(0),cyc=[0,0],tri=[0,0],guards=[0,0,0,0,0],mixed=0;
for(let l=0;l<5;l++){let I=R.flat().map((x,i)=>x===l?i:-1).filter(i=>i>=0);deg[l]=I.length;ok(new Set(I.map(F)).size===1&&new Set(I.flatMap(i=>[G(2*i),G(2*i+1)])).size===2&&I.every(i=>G(2*i)!==G(2*i+1)),"owner roots/ends");}
ok(new Set(Array.from({length:R.length*6},(_,i)=>F(i))).size===5&&new Set(Array.from({length:R.length*12},(_,i)=>G(i))).size===10&&new Set(Array.from({length:R.length*4},(_,i)=>H(i))).size===1&&faces.size===4*R.length,"actual topology");
for(let r of R){let L=r.filter(i=>i>=2);if(L.length===1)guards[L[0]]++;if(new Set(L).size>=2)mixed++;let seen=new Set;for(let j=0;j<3;j++){let I=[0,1,2,3,4,5].filter(i=>i!==j&&i!==j+3),h=r[I[0]];if(h<2&&I.every(i=>r[i]===h)&&L.length===0)seen.add(h)}for(let h of seen)cyc[h]++;
for(let h of [0,1])for(let v=0;v<4;v++)if(E.every(([a,b],i)=>(a===v||b===v)||r[i]===h)||E.every(([a,b],i)=>(a!==v&&b!==v)||r[i]===h))tri[h]++;
for(let v=0;v<4;v++){let a=E.map(([x,y],i)=>x===v||y===v?BigInt(deg[r[i]]):0n).filter(x=>x);ok(2n*(a[0]*a[1]+a[0]*a[2]+a[1]*a[2])<a[0]*a[1]*a[2],"strict");}}
ok(cyc.join()==='2,6'&&tri.every(c=>c===0)&&guards.slice(2).every(c=>c===6)&&Math.min(...deg)===6,"cycle only");
console.log({tets:R.length,owners:5,euler:10-2*R.length,deg,cyc,tri,guards,mixed})

function eligibleWeight(r,h,H,w3,w4){let w=0;for(let v=0;v<4;v++){if(E.every(([a,b],i)=>(a===v||b===v)||r[i]===h)||E.every(([a,b],i)=>(a!==v&&b!==v)||r[i]===h))w=Math.max(w,w3)}for(let j=0;j<3;j++){let I=[0,1,2,3,4,5].filter(i=>i!==j&&i!==j+3);if(I.every(i=>r[i]===h)&&H.has(r[j])&&H.has(r[j+3]))w=Math.max(w,w4)}return w}
function weight(R,h,H,w3,w4){return R.reduce((s,r)=>s+eligibleWeight(r,h,H,w3,w4),0)}
function guard(R,l,H){return R.filter(r=>r.filter(x=>!H.has(x)).length===1&&r.includes(l)).length}
function test(H,w3,w4,w,g){return [...H].every(h=>weight(R,h,H,w3,w4)>=w)&&deg.every((_,l)=>H.has(l)||guard(R,l,H)>=g)}
let closures=[];for(let [w3,w4,w,g]of [[2,3,6,6],[3,4,12,5]]){let H=new Set(deg.map((_,i)=>i)),rounds=[];while(true){let rem=[...H].filter(h=>weight(R,h,H,w3,w4)<w);if(!rem.length)break;rounds.push(rem);for(let h of rem)H.delete(h)}let valid=[];for(let m=0;m<1<<deg.length;m++){let K=new Set(deg.map((_,i)=>i).filter(i=>m>>i&1));if(test(K,w3,w4,w,g))valid.push(m);ok([...K].some(x=>!H.has(x))?!test(K,w3,w4,w,g):true,"maximal")};ok(test(H,w3,w4,w,g)===(valid.length>0),"equivalence");closures.push({w3,w4,w,g,rounds,H:[...H],valid})}
ok(closures[0].H.join()==="0,1"&&closures[0].valid.join()==="3"&&closures[1].H.length===0&&closures[1].valid.length===0,"actual mixed core closure");
console.log({closures});
