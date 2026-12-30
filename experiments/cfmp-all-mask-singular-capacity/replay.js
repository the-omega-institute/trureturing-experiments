// All 64 low masks: exact fractional-angle vertices and raw Gram/cofactor identities.
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b)),det=A=>A.length===0?1n:A[0].reduce((v,x,j)=>v+(j%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n),co=(A,i,j)=>(BigInt((i+j)%2?-1:1))*det(A.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j))),sets=(n,k,start=0)=>k===0?[[]]:Array.from({length:n-k-start+1},(_,j)=>j+start).flatMap(i=>sets(n,k-1,i+1).map(q=>[i,...q]));let gram=0,verts=0,systems=0;const ck=b=>{if(!b)throw Error("assert")};
for(let mask=0;mask<64;mask++){
 let ids=E.map((_,i)=>i).filter(i=>mask>>i&1),d=ids.length,rows=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>BigInt(i===j?-1:0))),b=Array(d).fill(0n);
 for(let v=0;v<4;v++){rows.push(ids.map(i=>BigInt(E[i].includes(v)?1:0)));b.push(2n)}
 let V=new Set;for(let I of sets(d+4,d)){let A=I.map(i=>rows[i]),c=I.map(i=>b[i]),D=det(A);if(!D)continue;let z=Array.from({length:d},(_,j)=>det(A.map((r,i)=>r.map((x,k)=>j===k?c[i]:x))));if(D<0n){D=-D;z=z.map(x=>-x)}if(rows.every((r,i)=>r.reduce((s,x,j)=>s+x*z[j],0n)<=D*b[i])){ck(z.every(x=>x%D===0n));V.add(z.map(x=>x/D).join(","))}systems++}
 let wanted=new Set([Array(d).fill(0).join(",")]);for(let i=0;i<d;i++){let w=Array(d).fill(0);w[i]=2;wanted.add(w.join(","));for(let j=i+1;j<d;j++)if(new Set([...E[ids[i]],...E[ids[j]]]).size===4){let w=Array(d).fill(0);w[i]=w[j]=2;wanted.add(w.join(","))}}
 for(let I of sets(d,3))if(new Set(I.flatMap(i=>E[ids[i]])).size===3){let w=Array(d).fill(0);for(let i of I)w[i]=1;wanted.add(w.join(","))}
 ck(V.size===wanted.size&&[...V].every(x=>wanted.has(x)));verts+=V.size;
 for(let panel=0;panel<25;panel++){let x=E.map((_,i)=>mask>>i&1?BigInt(2+(panel*7+i*11+mask*13)%19):1n),G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:-x[idx(i,j)])),D=det(G),C=G.map((_,i)=>G.map((_,j)=>co(G,i,j)));ck(C.every((r,i)=>r[i]<0n));for(let i=0;i<6;i++){let [u,v]=E[i],[w,z]=[0,1,2,3].filter(j=>j!==u&&j!==v),r=x[i],a=x[idx(u,w)],b=x[idx(u,z)],c=x[idx(v,z)],d=x[idx(v,w)],o=x[idx(w,z)],N=a*b+c*d+r*(a*c+b*d)-(r*r-1n)*o,D1=r*r+a*a+d*d+2n*r*a*d-1n,D2=r*r+b*b+c*c+2n*r*b*c-1n;ck(N===C[w][z]&&D1===-C[z][z]&&D2===-C[w][w]&&D1*D2-N*N===-(r*r-1n)*D);if(r===1n)ck(N>0n&&N*N===D1*D2);gram++}for(let i=0;i<4;i++)for(let j=0;j<4;j++)ck(co(C,i,j)===D*D*G[i][j])}
}
console.log("PASS",{masks:64,systems,verts,gram});
// True four-cycle singular block: high opposite slots zero (cosh1), repeated low cycle cosh r.
for(let x=1n;x<=100n;x++){let row=[x,1n,x,x,1n,x],G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:-row[idx(i,j)]));ck(det(G)===-16n*x*x)}
console.log("CYCLE PASS",100);