const ok=(v,m)=>{if(!v)throw Error(m)};
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p]))}
const PE=perms([0,1,2,3]).map(q=>E.map(([a,b])=>idx(q[a],q[b]))),canonical=r=>PE.map(p=>p.map(i=>r[i]).join('')).sort()[0];
const templates=[{"types":[1,1,5],"before":1,"R":[[0,1,0,0,1,0],[1,0,1,0,0,1],[0,0,1,0,2,2],[0,0,1,0,2,2],[0,0,2,0,1,2]],"P":[[1,0,0,3,[3,2,0,1]],[0,0,0,1,[1,2,3,0]],[1,2,1,3,[1,2,3,0]],[0,2,2,1,[2,3,1,0]],[1,1,3,1,[3,1,2,0]],[2,0,3,0,[0,1,3,2]],[2,2,4,0,[3,2,0,1]],[2,3,3,3,[0,2,1,3]],[3,2,4,2,[1,0,2,3]],[4,1,4,3,[1,3,0,2]]],"deg":[16,8,6]},{"types":[1,1,12],"before":2,"R":[[0,1,0,0,1,0],[1,0,1,0,0,1],[0,0,1,0,2,2],[0,0,1,0,2,2],[0,1,2,1,1,2]],"P":[[1,0,0,3,[3,2,0,1]],[0,0,0,1,[1,2,3,0]],[1,2,1,3,[1,2,3,0]],[0,2,2,1,[2,3,1,0]],[1,1,3,1,[3,1,2,0]],[2,0,3,0,[0,1,3,2]],[2,2,4,2,[1,0,2,3]],[2,3,3,3,[0,2,1,3]],[3,2,4,3,[0,1,3,2]],[4,0,4,1,[1,3,0,2]]],"deg":[14,10,6]},{"types":[5,7,7],"before":2,"R":[[0,1,0,0,1,0],[1,0,1,0,0,1],[0,0,2,0,1,2],[0,0,2,1,2,1],[0,0,2,1,2,1]],"P":[[1,0,0,3,[3,2,0,1]],[0,0,0,1,[1,2,3,0]],[1,2,1,3,[1,2,3,0]],[0,2,3,3,[0,1,3,2]],[1,1,4,3,[1,3,0,2]],[2,0,3,1,[1,3,0,2]],[2,1,2,3,[1,3,0,2]],[2,2,4,1,[0,2,1,3]],[3,0,4,0,[0,3,2,1]],[3,2,4,2,[1,0,2,3]]],"deg":[14,10,6]},{"types":[7,7,12],"before":2,"R":[[0,1,0,0,1,0],[1,0,1,0,0,1],[0,0,2,1,2,1],[0,0,2,1,2,1],[0,1,2,1,1,2]],"P":[[1,0,0,3,[3,2,0,1]],[0,0,0,1,[1,2,3,0]],[1,2,1,3,[1,2,3,0]],[0,2,2,3,[0,1,3,2]],[1,1,3,3,[1,3,0,2]],[2,0,3,0,[0,3,2,1]],[2,1,4,2,[0,2,1,3]],[2,2,3,2,[1,0,2,3]],[3,1,4,3,[1,3,0,2]],[4,0,4,1,[1,3,0,2]]],"deg":[12,12,6]}];
function ds(n){let p=Array.from({length:n},(_,i)=>i),f=x=>p[x]===x?x:p[x]=f(p[x]);return [f,(x,y)=>p[f(x)]=f(y)]}
function incidence(R,P,verify=true){let n=R.length,[F,U]=ds(6*n),[G,V]=ds(12*n),[H,W]=ds(4*n),faces=new Set;for(let [t,a,u,b,p] of P){ok(p[a]===b&&p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2===1,"odd face");for(let k of [4*t+a,4*u+b]){ok(!faces.has(k),"face unique");faces.add(k)}for(let v=0;v<4;v++)if(v!==a){W(4*t+v,4*u+p[v]);for(let w=v+1;w<4;w++)if(w!==a){let i=idx(v,w),j=idx(p[v],p[w]);if(verify)ok(R[t][i]===R[u][j],"labels");U(6*t+i,6*u+j);let q=p[v]>p[w]?1:0;V(12*t+2*i,12*u+2*j+q);V(12*t+2*i+1,12*u+2*j+1-q)}}}return [F,G,H,faces]}
function winding(X,mask){let adj=Array.from({length:30},()=>[]);for(let [i,[t,a,u,b,p]]of X.P.entries())for(let [j,[v,w]]of E.entries())if(v!==a&&w!==a){let x=6*t+j,y=6*u+idx(p[v],p[w]);adj[x].push([y,i,1]);adj[y].push([x,i,-1])}let wind=[];for(let l of [0,1,2]){let st=X.R.flat().indexOf(l),cur=st,prev=null,d=0;do{let [y,i,s]=adj[cur].find(([y,i,s])=>!prev||!(y===prev[0]&&i===prev[1]&&s===-prev[2]));d+=s*(Array.isArray(mask)?mask[i]:(mask>>i&1));prev=[cur,i,s];cur=y}while(cur!==st);wind.push(d)}return wind}
function group(X,mask,n,portCount){let R=Array.from({length:n},()=>X.R).flat(),off=5*n,P=[],aPorts=portCount-1;ok(Array.isArray(mask)?mask[1]===0&&mask[2]===0:!(mask&(1<<1|1<<2)),"cut records unshifted");for(let s=0;s<n;s++)for(let [i,[t,a,u,b,p]] of X.P.entries()){if(i===2&&s<aPorts||s===0&&i===1)continue;let z=(s+(Array.isArray(mask)?mask[i]:(mask>>i&1)))%n;P.push([5*s+t,a,5*z+u,b,p])}
for(let s=0;s<aPorts;s++){let L=off+2*s,Rp=L+1;R.push([0,0,1,1,1,0],[0,0,1,1,1,0]);P.push([5*s+1,2,Rp,0,[3,2,0,1]],[5*s+1,3,L,0,[2,3,1,0]],[L,1,Rp,1,[2,1,0,3]],[L,2,Rp,2,[1,0,2,3]])}
let B=off+2*aPorts;R.push([1,1,0,0,0,1],[1,1,0,0,0,1]);P.push([0,0,B,0,[0,1,3,2]],[0,1,B+1,0,[1,0,2,3]],[B,1,B+1,1,[2,1,0,3]],[B,2,B+1,2,[1,0,2,3]]);
let [F,G,H,faces]=incidence(R,P),roots=new Map,ports=[];ok(faces.size===4*R.length-2*portCount,"open faces");
for(let l=0;l<portCount;l++){let L=off+2*l,Rp=L+1;ports.push([L,Rp]);for(let j of [0,1,5]){let a=F(6*L+j);ok(a===F(6*Rp+j)&&!roots.has(a)&&G(12*L+2*j)===G(12*Rp+2*j+1)&&G(12*L+2*j+1)===G(12*Rp+2*j),"signed strand");roots.set(a,l)}}
let lowRoots=[...new Set(R.flat().map((x,i)=>x===2?i:-1).filter(i=>i>=0).map(F))];for(let [i,a]of lowRoots.entries()){ok(!roots.has(a),"low distinct");roots.set(a,portCount+i)}
let rr=R.map((r,t)=>r.map((_,j)=>roots.get(F(6*t+j))));ok(rr.flat().every(x=>x!==undefined),"exhaustive actual owners");incidence(rr,P);let deg=Array(portCount+lowRoots.length).fill(0);rr.flat().forEach(x=>deg[x]++);for(let l=0;l<deg.length;l++){let I=rr.flat().map((x,i)=>x===l?i:-1).filter(i=>i>=0),expect=l<portCount?3:1;ok(new Set(I.map(F)).size===expect&&new Set(I.flatMap(i=>[G(2*i),G(2*i+1)])).size===2*expect,"actual strands/circuit ends");}
ok(new Set(Array.from({length:4*R.length},(_,i)=>H(i))).size===1,"open corner connected");
let low={},high={};for(let [i,r]of rr.entries()){let islow=i<off&&i%5>=2,C=islow?low:high,k=canonical(r);C[k]=(C[k]??0)+1;if(islow){ok(Array.from({length:portCount},(_,x)=>x).every(x=>r.includes(x))&&r.filter(x=>x>=portCount).length===2,"all highs, two low slots")}else ok(r.every(x=>x<portCount),"high-only");}
ok(lowRoots.length===1&&deg[portCount]===6*n,"one private low");
for(let l=0;l<portCount;l++){for(let t of ports[l]){let r=rr[t];ok([0,1,5].every(j=>r[j]===l)&&[2,3,4].every(j=>r[j]===r[2]&&r[j]!==l&&r[j]<portCount),"pure high triangle graft");}}
return {R:rr,P,ports,deg,kind:X.types,mask,low,high,wind:winding(X,mask)}}
let pair=group(templates[0],0,1,2),triples=[group(templates[0],513,2,3)],quads=[group(templates[0],[2,0,0,2,0,0,1,0,0,2],3,4)];
function graph(h,edges,seed){let R=[],P=[],ports=Array.from({length:h},()=>[]),expected=Array(h).fill(0),m2=0,m3=0,m4=0,low=h;for(let [i,edge]of edges.entries()){let X=edge.length===2?pair:edge.length===3?triples[0]:quads[0],o=R.length,g=edge.length;if(g===2)m2++;else if(g===3)m3++;else m4++;R.push(...X.R.map(r=>r.map(x=>x<g?edge[x]:low+x-g)));P.push(...X.P.map(([t,f,u,b,p])=>[t+o,f,u+o,b,p]));for(let l=0;l<g;l++){ports[edge[l]].push(X.ports[l].map(t=>t+o));expected[edge[l]]+=X.deg[l]}for(let d of X.deg.slice(g)){expected.push(d);low++;}}
for(let pp of ports){ok(pp.length>=2&&pp.length%2===0,"even");for(let j=0;j<pp.length;j++)P.push([pp[j][1],3,pp[(j+1)%pp.length][0],3,j===1?[2,1,0,3]:[1,0,2,3]])}
let T=R.length,[F,G,H,faces]=incidence(R,P),roots=new Map,deg=new Map;ok(faces.size===4*T,"complete");for(let [i,x]of R.flat().entries()){if(roots.has(x))ok(roots.get(x)===F(i),"same");else roots.set(x,F(i));deg.set(x,(deg.get(x)||0)+1);ok(G(2*i)!==G(2*i+1),"no flip")}ok(new Set(roots.values()).size===roots.size&&new Set(Array.from({length:12*T},(_,i)=>G(i))).size===2*roots.size,"owner ends");ok(new Set(Array.from({length:4*T},(_,i)=>H(i))).size===1,"one link");let d=[...deg.entries()].sort((a,b)=>a[0]-b[0]).map(x=>x[1]);ok(d.join()===expected.join()&&d.slice(0,h).every(x=>x>=40),"degrees");ok(T===9*m2+16*m3+23*m4&&R.filter(r=>r.some(x=>x>=h)&&new Set(r).size===4).length===6*m3&&R.filter(r=>r.some(x=>x>=h)&&new Set(r).size===5).length===9*m4,"cells");for(let r of R)for(let v=0;v<4;v++){let a=E.map(([x,y],i)=>x===v||y===v?BigInt(d[r[i]]):0n).filter(x=>x);ok(2n*(a[0]*a[1]+a[0]*a[2]+a[1]*a[2])<a[0]*a[1]*a[2],"strict");}
ok(Array.from({length:h},(_,i)=>i).every(i=>R.some(r=>!r.includes(i))),"no universal");return [T,d,2*h-16*m2-30*m3-44*m4]}
let cases=0,tets=0;function run(h,ed){for(let s=0;s<4;s++){let p=graph(h,ed,s);cases++;tets+=p[0]}}
for(let h=4;h<=7;h++){let ed=[];for(let i=0;i<h;i++)for(let j=i+1;j<h;j++){ed.push([i,j],[i,j]);for(let k=j+1;k<h;k++){ed.push([i,j,k],[i,j,k]);for(let l=k+1;l<h;l++)ed.push([i,j,k,l],[i,j,k,l]);}}run(h,ed)}
for(let h=5;h<=12;h++){let ed=[];for(let i=0;i<h;i++)ed.push([i,(i+1)%h,(i+2)%h,(i+3)%h],[i,(i+1)%h,(i+2)%h,(i+3)%h]);ed.push([0,1],[0,1],[1,2,3],[1,2,3]);run(h,ed)}
let example=graph(5,[[0,1,2,3],[0,1,2,3],[1,2,3,4],[1,2,3,4],[0,4],[0,4],[0,1,4],[0,1,4]],0);
console.log(JSON.stringify({groupDegrees:[pair.deg,triples[0].deg,quads[0].deg],lowShapeCounts:[pair.low,triples[0].low,quads[0].low],highShapeCounts:[pair.high,triples[0].high,quads[0].high],cases,tets,example}));
// All rational controls use common denominator d; N,D are scaled by d^3.
const d=12n,N=(r,a,b,o,c,e)=>d*(a*b+c*e)+r*a*c+r*b*e-(r*r-d*d)*o,
D=(r,a,e)=>d*(r*r+a*a+e*e-d*d)+2n*r*a*e;
let tri=0,mixed=0,single=0,opp=0,sides=0;
for(let x=20n;x<=120n;x++)for(let y=13n;y<=120n;y++){
 let n=N(x,x,y,y,y,x),u=D(x,x,x),v=D(x,y,y);ok(7n*n*n<4n*u*v,"graft C bound");tri++}
for(let r=13n;r<20n;r++)for(let z=13n;z<=84n;z++)for(let a of [13n,19n,31n,85n])for(let b of [13n,19n,41n,90n]){
 let c=a+1n,e=b+2n,n=N(r,a,b,z,c,e),u=D(r,a,e),v=D(r,b,c);ok(n>=0n||n*n<u*v,"cannot flat at z<=7");mixed++}
for(let z=85n;z<=120n;z++)for(let a=13n;a<20n;a++)for(let b=13n;b<20n;b++){
 let n=N(z,a,b,13n,19n,19n);ok(n<0n,"singleton low cosine");single++;
 let q=N(z,20n,20n,z,20n,20n),u=D(z,20n,20n);ok(q+u<0n,"opposite uniform flat");opp++;
 for(let h=13n;h<20n;h++){
 let L=(z*z+z*d),den=z*z-d*d;ok(6n*L<7n*den,"cosh low-low <7/6");
 ok(16n*z*z*h*h>25n*(z*z-d*d)*(h*h-d*d),"low-high cosh >5/4");sides++;
 }}
let subsets=[0,0,0];for(let m=1;m<64;m++){let I=E.map((_,i)=>i).filter(i=>m>>i&1);if(I.length===1)subsets[0]++;else if(I.length===2&&I[1]===I[0]+3)subsets[1]++;else{ok(I.some(i=>I.some(j=>i!==j&&E[i].some(v=>E[j].includes(v)))),"adjacent low case");subsets[2]++}}
ok(subsets.join()==="6,3,54","all low subsets");
// 1/6 - (11/63)^3/6 > 1/7.
ok(63n**3n>7n*11n**3n,"sine lower >1/7");
console.log(JSON.stringify({tri,mixed,single,opp,sides,subsets}));
