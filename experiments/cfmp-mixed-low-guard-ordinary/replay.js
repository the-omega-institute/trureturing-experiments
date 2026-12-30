const ck=(x,m)=>{if(!x)throw Error(m)};
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));
const R=[[0,0,1,1,1,0],[0,0,1,1,1,0],[0,0,1,1,1,0],[0,0,1,1,1,0],[1,1,0,0,0,1],[1,1,0,0,0,1],[1,1,0,0,0,1],[1,1,0,0,0,1],[0,1,1,0,1,0],[0,1,1,0,1,0],[2,3,0,0,0,1],[2,3,0,0,0,1],[2,3,0,0,0,1],[2,1,0,0,0,3],[2,1,0,0,0,3],[2,1,0,0,0,3]],P=[[7,3,6,3,[0,2,1,3]],[5,3,4,3,[0,2,1,3]],[15,3,10,3,[1,0,2,3]],[14,3,12,3,[1,0,2,3]],[13,3,11,3,[1,0,2,3]],[9,2,0,0,[2,1,0,3]],[9,1,2,0,[3,0,1,2]],[8,2,3,0,[2,1,0,3]],[8,1,2,1,[3,1,2,0]],[3,2,1,1,[0,2,1,3]],[3,1,0,1,[2,1,0,3]],[2,2,1,2,[1,0,2,3]],[1,0,0,2,[2,1,0,3]],[3,3,2,3,[1,0,2,3]],[1,3,0,3,[0,2,1,3]],[15,1,6,0,[1,0,2,3]],[14,1,11,0,[1,0,2,3]],[13,1,7,1,[2,1,0,3]],[12,0,8,0,[0,1,3,2]],[10,0,4,0,[0,2,1,3]],[9,3,4,2,[1,3,0,2]],[9,0,4,1,[1,2,3,0]],[8,3,5,0,[2,3,1,0]],[7,2,5,1,[0,2,1,3]],[7,0,6,2,[2,1,0,3]],[6,1,5,2,[0,2,1,3]],[15,0,13,0,[0,2,1,3]],[14,0,10,1,[1,0,2,3]],[12,1,11,1,[2,1,0,3]],[15,2,14,2,[1,0,2,3]],[13,2,12,2,[1,0,2,3]],[11,2,10,2,[1,0,2,3]]];
function ds(n){let p=Array.from({length:n},(_,i)=>i),f=x=>p[x]===x?x:p[x]=f(p[x]);return [f,(x,y)=>p[f(x)]=f(y)]}
let [F,U]=ds(96),[G,V]=ds(192),[H,W]=ds(64),[J,K]=ds(16),faces=new Set;
for(let [t,a,u,b,p]of P){ck(p[a]===b&&new Set(p).size===4&&p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2===1,"odd face map");K(t,u);for(let k of [4*t+a,4*u+b]){ck(!faces.has(k),"face unique");faces.add(k)}for(let v=0;v<4;v++)if(v!==a){W(4*t+v,4*u+p[v]);for(let w=v+1;w<4;w++)if(w!==a){let i=idx(v,w),j=idx(p[v],p[w]);ck(R[t][i]===R[u][j],"actual labels");U(6*t+i,6*u+j);let q=p[v]>p[w]?1:0;V(12*t+2*i,12*u+2*j+q);V(12*t+2*i+1,12*u+2*j+1-q);}}}
let deg=[0,0,0,0];for(let l=0;l<4;l++){let I=R.flatMap((r,t)=>r.map((x,i)=>x===l?6*t+i:-1)).filter(i=>i>=0);deg[l]=I.length;ck(new Set(I.map(F)).size===1&&new Set(I.flatMap(i=>[G(2*i),G(2*i+1)])).size===2&&I.every(i=>G(2*i)!==G(2*i+1)),"actual owner/ends")}
ck(deg.join()==="48,36,6,6"&&faces.size===64&&new Set(Array.from({length:16},(_,i)=>J(i))).size===1&&new Set(Array.from({length:64},(_,i)=>H(i))).size===1,"actual topology");
for(let r of R)for(let v=0;v<4;v++){let a=E.map(([x,y],i)=>x===v||y===v?BigInt(deg[r[i]]):0n).filter(x=>x);ck(3001n*(a[0]*a[1]+a[0]*a[2]+a[1]*a[2])<1500n*a[0]*a[1]*a[2],"strict independent target share")}
let tris=[0,0],adj=[0,0,0,0],sg=[0,0,0,0];for(let r of R){for(let h of [0,1]){if(Array.from({length:4},(_,v)=>v).some(v=>E.every(([a,b],i)=>(a===v||b===v)?r[i]!==h:r[i]===h)&&new Set(E.map(([a,b],i)=>a===v||b===v?r[i]:-1).filter(x=>x>=0)).size===1))tris[h]++}
let L=r.map((x,i)=>x>=2?i:-1).filter(i=>i>=0);if(L.length===1)sg[r[L[0]]]++;if(L.length===2&&E[L[0]].some(x=>E[L[1]].includes(x)))for(let i of L)adj[r[i]]++;
}ck(tris.join()==="4,4"&&adj.join()==="0,0,6,6"&&sg.every(x=>x===0),"actual new guard pattern");
ck(R.every(r=>r.filter(x=>x===2).length<=1&&r.filter(x=>x===3).length<=1),"neither low any old high witness");
// Low labels have no repeated slots, hence any mask containing either low fails the old high requirement;
// every other mask excludes both low labels, which always co-occur, hence cannot have singleton guards.
for(let m=0;m<16;m++){if(m&12)continue;ck(R.every(r=>r.filter(x=>!(m>>x&1)).length!==1||!r.some(x=>x>=2)),"old core impossible")}
const add=(u,v)=>Array.from({length:Math.max(u.length,v.length)},(_,i)=>(u[i]??0n)+(v[i]??0n)),mul=(u,v)=>{let s=Array(u.length+v.length-1).fill(0n);for(let i=0;i<u.length;i++)for(let j=0;j<v.length;j++)s[i+j]+=u[i]*v[j];return s},sc=(u,a)=>u.map(x=>x*a),r=[3n,1n],r2=mul(r,r);
let coefficients=0,min=null;for(let a of [3n,4n])for(let b of [3n,4n])for(let c of [3n,4n]){
 let N=add(add(sc(r2,3n*(b-3n)),sc(r,c*(3n+a))),[a*b+9n]),
 D1=add(sc(r2,6n*(3n+a)),[a*a-9n]),
 D2=add(add(sc(r2,9n),sc(r,2n*b*c)),[b*b+c*c-9n]),
 z=add(sc(mul(D1,D2),1249n**2n),sc(mul(N,N),-(2500n**2n)));
 ck(z.length===5&&z.every(i=>i>0n),"all shifted coefficients positive");coefficients+=z.length;for(let v of z)if(min===null||v<min)min=v;
}
ck(7n*2500n<18n*1249n,"single endpoint quantitative");
ck(7n*400n<10n*289n&&4n*(17n*1250n+20n)**2n<3n*(20n*1250n)**2n,"high angle margin");
console.log({tets:16,deg,euler:-24,tris,adj,sg,coefficients,min:String(min)});

{
// Mixed double- and triple-low literal carrier: retain same prior 16 rows, add 10 star rows, cross-swap mono-high pair.
const R2=[[0,0,1,1,1,0],[0,0,1,1,1,0],[0,0,1,1,1,0],[0,0,1,1,1,0],[1,1,0,0,0,1],[1,1,0,0,0,1],[1,1,0,0,0,1],[1,1,0,0,0,1],[0,1,1,0,1,0],[0,1,1,0,1,0],[2,3,0,0,0,1],[2,3,0,0,0,1],[2,3,0,0,0,1],[2,1,0,0,0,3],[2,1,0,0,0,3],[2,1,0,0,0,3],[4,5,6,0,0,0],[4,5,6,0,0,0],[4,5,6,0,0,0],[4,5,6,0,0,0],[4,5,6,0,0,0],[5,4,6,0,0,0],[5,4,6,0,0,0],[5,4,6,0,0,0],[5,4,6,0,0,0],[5,4,6,0,0,0]],P2=[[7,3,6,3,[0,2,1,3]],[5,3,4,3,[0,2,1,3]],[15,3,10,3,[1,0,2,3]],[14,3,12,3,[1,0,2,3]],[13,3,11,3,[1,0,2,3]],[9,2,0,0,[2,1,0,3]],[9,1,2,0,[3,0,1,2]],[8,2,3,0,[2,1,0,3]],[8,1,2,1,[3,1,2,0]],[3,2,1,1,[0,2,1,3]],[3,1,0,1,[2,1,0,3]],[2,2,1,2,[1,0,2,3]],[1,0,0,2,[2,1,0,3]],[1,3,0,3,[0,2,1,3]],[15,1,6,0,[1,0,2,3]],[14,1,11,0,[1,0,2,3]],[13,1,7,1,[2,1,0,3]],[12,0,8,0,[0,1,3,2]],[10,0,4,0,[0,2,1,3]],[9,3,4,2,[1,3,0,2]],[9,0,4,1,[1,2,3,0]],[8,3,5,0,[2,3,1,0]],[7,2,5,1,[0,2,1,3]],[7,0,6,2,[2,1,0,3]],[6,1,5,2,[0,2,1,3]],[15,0,13,0,[0,2,1,3]],[14,0,10,1,[1,0,2,3]],[12,1,11,1,[2,1,0,3]],[15,2,14,2,[1,0,2,3]],[13,2,12,2,[1,0,2,3]],[11,2,10,2,[1,0,2,3]],[16,1,21,2,[0,2,1,3]],[16,2,22,1,[0,2,1,3]],[16,3,23,3,[0,2,1,3]],[17,1,22,2,[0,2,1,3]],[17,2,23,1,[0,2,1,3]],[17,3,24,3,[0,2,1,3]],[18,1,23,2,[0,2,1,3]],[18,2,24,1,[0,2,1,3]],[18,3,25,3,[0,2,1,3]],[19,1,24,2,[0,2,1,3]],[19,2,25,1,[0,2,1,3]],[19,3,21,3,[0,2,1,3]],[20,1,25,2,[0,2,1,3]],[20,2,21,1,[0,2,1,3]],[20,3,22,3,[0,2,1,3]],[16,0,23,0,[0,3,2,1]],[17,0,21,0,[0,1,3,2]],[18,0,22,0,[0,2,1,3]],[19,0,24,0,[0,3,2,1]],[3,3,25,0,[1,2,3,0]],[20,0,2,3,[3,0,1,2]]],n=R2.length;
let [F,U]=ds(6*n),[G,V]=ds(12*n),[H,W]=ds(4*n),[J,K]=ds(n),faces=new Set;
for(let [t,a,u,b,p]of P2){ck(p[a]===b&&new Set(p).size===4&&p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2===1,"mixed odd face");K(t,u);
 for(let k of [4*t+a,4*u+b]){ck(!faces.has(k),"mixed face unique");faces.add(k)}
 for(let v=0;v<4;v++)if(v!==a){W(4*t+v,4*u+p[v]);for(let w=v+1;w<4;w++)if(w!==a){let i=idx(v,w),j=idx(p[v],p[w]);ck(R2[t][i]===R2[u][j],"mixed labels");U(6*t+i,6*u+j);let q=p[v]>p[w]?1:0;V(12*t+2*i,12*u+2*j+q);V(12*t+2*i+1,12*u+2*j+1-q);}}}
let deg2=Array(7).fill(0);for(let l=0;l<7;l++){let I=R2.flatMap((r,t)=>r.map((x,i)=>x===l?6*t+i:-1)).filter(i=>i>=0);deg2[l]=I.length;ck(new Set(I.map(F)).size===1&&new Set(I.flatMap(i=>[G(2*i),G(2*i+1)])).size===2&&I.every(i=>G(2*i)!==G(2*i+1)),"mixed actual owner/ends")}
ck(deg2.join()==="78,36,6,6,10,10,10"&&faces.size===4*n&&new Set(Array.from({length:n},(_,i)=>J(i))).size===1,"mixed actual topology");
let cornerRoots=[...new Set(Array.from({length:4*n},(_,i)=>H(i)))],links=cornerRoots.map(v=>{let T=Array.from({length:4*n},(_,i)=>i).filter(i=>H(i)===v),Vtx=new Set;for(let k of T){let t=Math.floor(k/4),j=k%4;for(let i=0;i<6;i++)if(E[i].includes(j))Vtx.add(G(12*t+2*i+E[i].indexOf(j)))}return [T.length,Vtx.size,Vtx.size-T.length/2]});ck(links.length===2&&links.map(x=>x[2]).sort((a,b)=>a-b).join()==="-36,-2","true two links");
let ht=[0,0],D=Array(7).fill(0),T=Array(7).fill(0);
for(let r of R2){for(let v=0;v<4;v++){let a=E.map(([x,y],i)=>x===v||y===v?BigInt(deg2[r[i]]):0n).filter(x=>x);ck(3001n*(a[0]*a[1]+a[0]*a[2]+a[1]*a[2])<1500n*a[0]*a[1]*a[2],"mixed strict allocation")}
 for(let h of [0,1]){if(Array.from({length:4},(_,v)=>v).some(v=>E.every(([a,b],i)=>(a===v||b===v)?r[i]!==h:r[i]===h)&&new Set(E.map(([a,b],i)=>a===v||b===v?r[i]:-1).filter(x=>x>=0)).size===1))ht[h]++}
 let L=r.map((x,i)=>x>=2?i:-1).filter(i=>i>=0);
 ck(L.length!==1,"zero singleton mixed");
 if(L.length!==0){ck(L.length===2||L.length===3,"guard type");ck(L.every(i=>L.every(j=>i===j||E[i].some(x=>E[j].includes(x)))),"all low slots adjacent");for(let i of L)(L.length===2?D:T)[r[i]]++;}
 ck([2,3,4,5,6].every(l=>r.filter(x=>x===l).length<=1),"no low old high witness");
}
ck(ht.join()==="4,4"&&D.join()==="0,0,6,6,0,0,0"&&T.join()==="0,0,0,0,10,10,10"&&D.every((d,i)=>i<2||7*d+6*T[i]>=42),"mixed all new guards");
for(let m=0;m<128;m++){if(m&124)continue;ck(R2.every(r=>r.filter(x=>!(m>>x&1)).length!==1||!r.some(x=>x>=2)),"mixed old mask impossible")}
// Star/triangle two extra low corner coefficients (scale 2500).
const r3=mul(r2,r);
let coeff=0,min=null;
for(let u of [50n,63n])for(let v of [50n,63n])for(let type of [0,1]){
 let N,D1,D2;
 if(type===0){N=add(sc(r2,50n*(u+v)),[u*v+2500n]);D1=add(sc(r2,100n*(50n+v)),[v*v-2500n]);D2=add(sc(r2,100n*(50n+u)),[u*u-2500n]);}
 else {N=add(add(sc(r2,50n*(u+v-50n)),sc(r,50n*(u+v))),[2500n]);D1=add(add(sc(r3,5000n),sc(r2,7500n)),[-2500n]);D2=add(add(sc(r2,2500n),sc(r,2n*u*v)),[u*u+v*v-2500n]);}
 let z=add(sc(mul(D1,D2),31n**2n),sc(mul(N,N),-(50n**2n)));
 ck(z.length===(type===0?5:6)&&z.every(i=>i>0n),"triple guard shifted coefficients");coeff+=z.length;for(let x of z)if(min===null||x<min)min=x;
}
ck(113n*1000000n<152n*863n**2n&&4n*(863n*1250n+1000n)**2n<3n*(1000n*1250n)**2n,"new high margin");
let a=44n,b=49n,num=720n*b**6n-360n*a*a*b**4n+30n*a**4n*b*b-a**6n,den=720n*b**6n;
ck(2500n*num>1551n*den,"cos(2pi/7)>31/50+1/2500");
console.log({mixedTets:n,deg:deg2,links,ht,D,T,tripleCoefficients:coeff,tripleMinimum:String(min)});
}

{
// Opposite-slot free variant: literal 16 cells, two low-opposite cells plus four low-adjacent cells.
const R3=[[0,0,1,1,1,0],[0,0,1,1,1,0],[0,0,1,1,1,0],[0,0,1,1,1,0],[1,1,0,0,0,1],[1,1,0,0,0,1],[1,1,0,0,0,1],[1,1,0,0,0,1],[0,1,1,0,1,0],[0,1,1,0,1,0],[2,0,0,3,0,1],[2,1,1,3,1,0],[2,3,0,1,0,1],[2,1,1,0,0,3],[2,3,1,0,1,1],[2,1,0,1,1,3]],P3=[[7,3,6,3,[0,2,1,3]],[5,3,4,3,[1,0,2,3]],[14,2,11,2,[1,0,2,3]],[15,0,11,1,[1,2,3,0]],[15,3,14,3,[1,0,2,3]],[13,3,12,3,[1,0,2,3]],[15,1,3,2,[1,2,3,0]],[14,0,0,2,[2,3,1,0]],[13,1,2,2,[3,2,0,1]],[12,0,2,0,[0,1,3,2]],[9,2,8,1,[2,3,1,0]],[9,1,3,1,[3,1,2,0]],[8,2,0,0,[2,1,0,3]],[3,0,1,1,[1,0,2,3]],[2,1,1,0,[1,0,2,3]],[1,2,0,1,[0,2,1,3]],[3,3,2,3,[1,0,2,3]],[1,3,0,3,[1,0,2,3]],[9,3,8,0,[1,2,3,0]],[9,0,7,2,[2,0,3,1]],[8,3,5,1,[0,3,2,1]],[7,1,4,2,[0,2,1,3]],[7,0,5,2,[2,1,0,3]],[6,2,5,0,[2,1,0,3]],[6,1,4,1,[2,1,0,3]],[6,0,4,0,[0,2,1,3]],[14,1,10,0,[2,0,3,1]],[12,1,11,0,[2,0,3,1]],[13,0,10,1,[1,2,3,0]],[12,2,10,2,[1,0,2,3]],[15,2,10,3,[0,1,3,2]],[13,2,11,3,[0,1,3,2]]],n=R3.length;
let [F,U]=ds(6*n),[G,V]=ds(12*n),[H,W]=ds(4*n),[J,K]=ds(n),faces=new Set;
for(let [t,a,u,b,p]of P3){ck(p[a]===b&&new Set(p).size===4&&p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2===1,"opposite-free odd face");K(t,u);for(let k of [4*t+a,4*u+b]){ck(!faces.has(k),"opposite-free face unique");faces.add(k)}
for(let v=0;v<4;v++)if(v!==a){W(4*t+v,4*u+p[v]);for(let w=v+1;w<4;w++)if(w!==a){let i=idx(v,w),j=idx(p[v],p[w]);ck(R3[t][i]===R3[u][j],"opposite-free labels");U(6*t+i,6*u+j);let q=p[v]>p[w]?1:0;V(12*t+2*i,12*u+2*j+q);V(12*t+2*i+1,12*u+2*j+1-q);}}}
let deg3=Array(4).fill(0);for(let l=0;l<4;l++){let I=R3.flatMap((r,t)=>r.map((x,i)=>x===l?6*t+i:-1)).filter(i=>i>=0);deg3[l]=I.length;ck(new Set(I.map(F)).size===1&&new Set(I.flatMap(i=>[G(2*i),G(2*i+1)])).size===2&&I.every(i=>G(2*i)!==G(2*i+1)),"opposite-free actual owner/ends")}
ck(deg3.join()==="40,44,6,6"&&faces.size===4*n&&new Set(Array.from({length:n},(_,i)=>J(i))).size===1&&new Set(Array.from({length:4*n},(_,i)=>H(i))).size===1,"opposite-free topology");
let ht=[0,0],oldD=[0,0,0,0],newD=[0,0,0,0],opp=0;
for(let r of R3){for(let v=0;v<4;v++){let a=E.map(([x,y],i)=>x===v||y===v?BigInt(deg3[r[i]]):0n).filter(x=>x);ck(3001n*(a[0]*a[1]+a[0]*a[2]+a[1]*a[2])<1500n*a[0]*a[1]*a[2],"opposite-free allocation")}
 for(let h of [0,1])if(Array.from({length:4},(_,v)=>v).some(v=>E.every(([a,b],i)=>(a===v||b===v)?r[i]!==h:r[i]===h)&&new Set(E.map(([a,b],i)=>a===v||b===v?r[i]:-1).filter(x=>x>=0)).size===1))ht[h]++;
 let L=r.map((x,i)=>x>=2?i:-1).filter(i=>i>=0);
 ck(L.length===0||L.length===2&&r[L[0]]!==r[L[1]],"two distinct low or none");
 if(L.length===2){let adj=E[L[0]].some(x=>E[L[1]].includes(x));if(!adj)opp++;for(let i of L){newD[r[i]]++;if(adj)oldD[r[i]]++;}}
}
ck(ht.join()==="4,4"&&oldD.join()==="0,0,4,4"&&newD.join()==="0,0,6,6"&&opp===2,"opposite-free strict extension");
console.log({oppositeFreeTets:n,deg:deg3,euler:-24,ht,oldD,newD,opp});
}
