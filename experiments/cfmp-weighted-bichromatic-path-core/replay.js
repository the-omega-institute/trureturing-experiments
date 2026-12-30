// Literal path-pair carrier and exact rational local checks (no floating geometry).
const ck=(x,m)=>{if(!x)throw Error(m)};
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]], idx=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));
const R=Array.from({length:9},(_,i)=>i<3?[0,1,1,0,1,0]:i<6?[0,1,2,0,1,0]:[1,0,2,1,0,1]);
const P=[[3,1,6,2,[0,2,1,3]],[3,2,7,1,[0,2,1,3]],[4,1,8,2,[0,2,1,3]],[4,2,6,1,[0,2,1,3]],[5,1,8,1,[3,1,2,0]],[5,2,7,2,[3,1,2,0]],[0,0,4,3,[3,0,1,2]],[0,3,1,3,[2,1,0,3]],[1,0,5,3,[3,0,1,2]],[2,0,3,3,[3,0,1,2]],[2,3,5,0,[1,2,3,0]],[3,0,4,0,[0,3,2,1]],[0,1,0,2,[3,2,0,1]],[1,1,6,3,[1,3,0,2]],[1,2,2,1,[2,3,1,0]],[2,2,6,0,[1,3,0,2]],[7,0,7,3,[3,0,1,2]],[8,0,8,3,[3,0,1,2]]];
function ds(n){let p=Array.from({length:n},(_,i)=>i),f=x=>p[x]===x?x:p[x]=f(p[x]);return [f,(x,y)=>p[f(x)]=f(y)]}
let [F,U]=ds(54),[G,V]=ds(108),[H,W]=ds(36),[J,K]=ds(9),faces=new Set();
for(let [t,a,u,b,p]of P){ck(p[a]===b&&new Set(p).size===4&&p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2===1,"odd face");K(t,u);for(let k of [4*t+a,4*u+b]){ck(!faces.has(k),"face unique");faces.add(k)}for(let v=0;v<4;v++)if(v!==a){W(4*t+v,4*u+p[v]);for(let w=v+1;w<4;w++)if(w!==a){let i=idx(v,w),j=idx(p[v],p[w]);ck(R[t][i]===R[u][j],"actual labels");U(6*t+i,6*u+j);let q=p[v]>p[w]?1:0;V(12*t+2*i,12*u+2*j+q);V(12*t+2*i+1,12*u+2*j+1-q);}}}
let deg=[0,0,0];for(let l=0;l<3;l++){let I=R.flatMap((r,t)=>r.map((x,i)=>x===l?6*t+i:-1)).filter(i=>i>=0);deg[l]=I.length;ck(new Set(I.map(F)).size===1&&new Set(I.flatMap(i=>[G(2*i),G(2*i+1)])).size===2&&I.every(i=>G(2*i)!==G(2*i+1)),"actual owner/ends")}
ck(deg.join()==="24,24,6"&&faces.size===36&&new Set(Array.from({length:9},(_,i)=>J(i))).size===1&&new Set(Array.from({length:36},(_,i)=>H(i))).size===1,"actual topology");
for(let r of R)for(let v=0;v<4;v++){let a=E.map(([x,y],i)=>x===v||y===v?BigInt(deg[r[i]]):0n).filter(x=>x);ck(3001n*(a[0]*a[1]+a[0]*a[2]+a[1]*a[2])<1500n*a[0]*a[1]*a[2],"strict independent target share")}
function best(r,h,H,newP){let w=0;for(let v=0;v<4;v++){if(E.every(([a,b],i)=>(a===v||b===v)||r[i]===h)||E.every(([a,b],i)=>(a!==v&&b!==v)||r[i]===h))w=Math.max(w,4)}
for(let j=0;j<3;j++){let I=[0,1,2,3,4,5].filter(i=>i!==j&&i!==j+3);if(I.every(i=>r[i]===h)&&H.has(r[j])&&H.has(r[j+3]))w=Math.max(w,6);if(r[j]===h&&r[j+3]===h&&I.every(i=>H.has(r[i])))w=Math.max(w,3)}
if(newP)for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=b+1;c<6;c++){
 let I=[a,b,c],L=r.filter((_,i)=>!I.includes(i));
 if(I.every(i=>r[i]===h)&&L.every(v=>H.has(v))&&Array.from({length:4},(_,v)=>I.filter(i=>E[i].includes(v)).length).sort().join()==="1,1,2,2")w=Math.max(w,4);
}
return w}
function wt(h,H,newP){return R.reduce((s,r)=>s+best(r,h,H,newP),0)}
function pred(H,newP){return [...H].every(h=>wt(h,H,newP)>=12)&&deg.every((_,l)=>H.has(l)||R.filter(r=>r.filter(x=>!H.has(x)).length===1&&r.includes(l)).length>=6)}
let old=[],now=[];for(let m=0;m<8;m++){let H=new Set(deg.map((_,i)=>i).filter(i=>m>>i&1));if(pred(H,false))old.push(m);if(pred(H,true))now.push(m)}ck(old.length===0&&now.join()==="3","strict new core");ck(wt(0,new Set([0,1]),false)===9&&wt(1,new Set([0,1]),false)===9,"old exact weights");
let panels=0,positive=0,negative=0;for(let D of [20n,100n])for(let X=27n*D/20n;X<=10n*D;X+=3n)for(let Y=D+1n;Y<=X;Y+=2n){
 // homogeneous denominators; M/E is exact middle raw cosine
 let n=Y*Y+X*Y-X*X+X*D;
 let M=X**3n+X*Y*Y-X*X*Y+2n*X*Y*D+Y*D*D;
 // multiply E by D, avoid any division
 let ED=(2n*X*X+Y*Y-D*D)*D+2n*X*X*Y;
 if(n>0n){ck(5n*M<4n*ED,"middle raw bound");positive++}else negative++;
 panels++;
}
ck(5n*45503n<4n*58320n&&5n*143n<4n*200n&&5n*27n<4n*34n,"endpoint exact ratios");
ck(4n*1001n*1001n<3n*1250n*1250n,"sqrt3/2>4/5+1/1250");

let ap=0,midChecks=0;let seed=1867;
const rnd=(n)=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed)%n};
for(let i=0;i<60000;i++){
 let D=100n,X=135n+rnd(2000n),A=D+1n+rnd(X-D),B=D+1n+rnd(X-D),C=D+1n+rnd(X-D);
 // End maximizer square >1/4?
 if(4n*X*X*(B+D)>(2n*X-D)*(2n*X*X+B*D-D*D)){
   const ED=v=>(v*v+2n*X*X-D*D)*D+2n*X*X*v;
   let M=X**3n+X*A*C+X*(A+C)*D-(X*X-D*D)*B;
   ck(M<=0n||36n*M*M<25n*ED(A)*ED(C),"arbitrary middle endpoint implication");
   for(let a of [D,X])for(let c of [D,X]){
      let M=X**3n+X*a*c+X*(a+c)*D-(X*X-D*D)*B;
      ck(M<=0n||36n*M*M<25n*ED(a)*ED(c),"arbitrary endpoint bound");midChecks++;
   }
 }
 ap++;
}
let a=27n,d=20n;
ck(-2n*a**3n+9n*a*a*d-11n*d**3n>0n,"xx lower endpoint");
ck(-9n*a**4n+50n*a**3n*d-43n*a*a*d*d-9n*d**4n>0n,"mixed lower endpoint");
ck(-36n*a*a+150n*a*d-86n*d*d>0n&&-36n*25n+150n*10n-86n*4n>0n,"mixed derivative endpoint");

let quantitative=0,qp=0;for(let i=0;i<60000;i++){
 let D=1000n,X=1731n+rnd(i%2===0?2300n:50000n);
 let A=D+1n+rnd(X-D),B=D+1n+rnd(X-D),C=D+1n+rnd(X-D);
 const pass=v=>1000000n*X*X*(v+D)>249001n*(2n*X-D)*(2n*X*X+v*D-D*D);
 if(pass(A)&&pass(B)&&pass(C)){
   const ED=v=>(v*v+2n*X*X-D*D)*D+2n*X*X*v;
   let M=X**3n+X*A*C+X*(A+C)*D-(X*X-D*D)*B;
   if(X>=4n*D){ck(2n*A>X&&2n*B>X&&2n*C>X,"half-threshold");ck(M<=0n||16n*M*M<9n*ED(A)*ED(C),"large-x quantitative middle")}
   else ck(M<=0n||1200n**2n*M*M<1009n**2n*ED(A)*ED(C),"bounded-x quantitative middle");
   quantitative++;
 }qp++;
}
ck(3n*1000000n<14n*249001n,"3/14 < .499²");
ck(30n*(17n-10n)*10n>4n*17n*27n&&30n*3n>4n*4n*5n,"derivative concavity endpoints");
ck(4n*(1009n*1250n+1200n)**2n<3n*(1200n*1250n)**2n,"quantitative middle margin");
console.log({tets:R.length,owners:3,deg,euler:6-2*R.length,old,now,panels,positive,negative,ap,midChecks,qp,quantitative});
