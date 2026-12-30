const ok=(a,m)=>{if(!a)throw Error(m)};
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));
function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p]))}
const P=perms([0,1,2,3]),PE=P.map(q=>E.map(([a,b])=>idx(q[a],q[b]))),odd=p=>p.reduce((s,v,i)=>s+p.slice(i+1).filter(w=>w<v).length,0)%2;
const base=[[1,0,0,3,[3,2,0,1]],[3,3,4,1,[0,3,2,1]],[2,3,4,3,[0,2,1,3]],[0,0,0,1,[1,2,3,0]],[2,2,4,2,[0,3,2,1]],[0,2,3,2,[3,1,2,0]],[1,2,1,3,[1,2,3,0]],[2,0,1,1,[1,3,0,2]],[3,0,2,1,[1,3,0,2]],[4,0,3,1,[1,0,2,3]]],R0=[[0,1,0,0,1,0],[1,0,1,0,0,1],[1,2,2,0,0,1],[1,1,0,2,0,2],[2,1,1,2,0,1]],arr=n=>Array.from({length:n},(_,i)=>i),find=(p,i)=>p[i]===i?i:p[i]=find(p,p[i]),join=(p,i,j)=>p[find(p,i)]=find(p,j);
// Local three-cell block: actual high caps1 (global saturation would force all-flat), low cap2.
const R=R0.slice(2),opp=[3,4,5,0,1,2];let prior=0,after=0,counts=[],states=[];
for(let order of perms([0,1,2])){let rank=arr(3);order.forEach((e,i)=>rank[e]=i);let C=[];
for(let t=0;t<3;t++)for(let j=0;j<3;j++){let fr=PE.filter(p=>[j,j+3].includes(p[0])&&[j,j+3].includes(p[3])).map(p=>p.map(i=>rank[R[t][i]])),safe=([r,a,b,o,c,d])=>{let q=(a,b,r,o)=>Math.min(a,b)>=Math.min(r,o)&&Math.max(a,b)>=Math.max(r,o);return q(a,c,r,o)||q(b,d,r,o)||q(a,c,r,r)&&q(b,d,o,o)||q(a,c,o,o)&&q(b,d,r,r)};C.push({t,j,fr,ok:!fr.some(safe)})}
let force=C.map(x=>C.map((y,i)=>x.fr.some(v=>y.fr.some(w=>[0,3].every(j=>w[j]>=v[j])&&[1,2,4,5].every(j=>w[j]<=v[j])))?i:-1).filter(i=>i>=0));let count=0;
for(let a=-1;a<3;a++)for(let b=-1;b<3;b++)for(let c=-1;c<3;c++){let S=[a,b,c],pi=[0,0,0];if(S.every(j=>j<0))continue;let fail=false;S.forEach((j,t)=>{if(j<0)return;if(!C[3*t+j].ok||force[3*t+j].some(i=>S[i/3|0]!==i%3))fail=true;pi[R[t][j]]++;pi[R[t][j+3]]++});if(fail||pi[2]>2)continue;prior++;count++;states.push({order,S,pi});let cap=0;for(let t=0;t<3;t++)if(S[t]<0){let I=R[t].map((e,i)=>e===2?i:-1).filter(i=>i>=0);ok(I.length===2,"two low slots");cap+=opp[I[0]]===I[1]?2:1}if(2-pi[2]===0?cap===0:2-pi[2]<cap)after++}
counts.push(count)}
ok(prior===16 && counts.join()==="2,3,1,4,3,3","all high counts");


const old=states.filter(S=>S.pi[0]<=1&&S.pi[1]<=1),cap2=states.filter(S=>S.pi[0]<=2&&S.pi[1]<=2),cap3=states.filter(S=>S.pi[0]<=3&&S.pi[1]<=3);
ok(old.length===5&&cap2.length===12&&cap3.length===14,"cap filters");
let classes=[0,0,0,0];
for(let S of states.filter(S=>!old.includes(S))){
 if(S.S[0]===2){ok(S.pi[1]>=2,"mixed B witness");classes[0]++;}
 else if(S.S[0]===1){ok(S.pi[0]>=2,"mixed A witness");classes[1]++;}
 else if(S.S[0]===0){ok(S.pi[0]>=2&&S.pi[1]>=2,"high-high witness");classes[2]++;}
 else{ok(S.S[0]===-1&&S.S[1]===-1&&S.S[2]===2&&S.pi[1]>=2,"third B witness");classes[3]++;}
}
ok(classes.join()==="3,2,4,2","eleven extra states");
const frames=[[0,[1,2,0,3],[1,1,0,2,0,2]],[0,[1,3,0,2],[0,1,1,2,0,2]],[0,[0,1,2,3],[1,2,2,0,0,1]],[2,[0,3,1,2],[1,2,1,1,2,0]]];
for(let [t,p,row] of frames)ok(E.every(([a,b],i)=>row[i]===R[t][idx(p[a],p[b])]),"actual frames");
const N=(r,a,b,o,c,d)=>a*b+c*d+r*a*c+r*b*d-(r*r-1n)*o;
const D=(r,a,d)=>r*r+a*a+d*d+2n*r*a*d-1n;
let triples=0,negB=0,negA=0;for(let x=2n;x<=40n;x++)for(let y=2n;y<=40n;y++)for(let z=2n;z<=40n;z++){
let nb=N(y,y,x,z,x,z),na=N(x,y,y,z,x,z);
ok(nb===(y+1n)*(x*y+z*(x-y+1n)),"mixed B identity");
ok(na===y*y+x*x*y+z*(x+x*y-x*x+1n),"mixed A identity");
if(nb<0n){negB++;ok(y>x+1n,"B lower");}
if(na<0n){negA++;ok(x>y+1n,"A lower");}
triples++;}
let triangles=0,starAngles=0;for(let x=2n;x<=80n;x++)for(let y=2n;y<=80n;y++){
let n=N(x,x,y,y,y,x),d1=D(x,x,x),d2=D(x,y,y);
ok(n===(x+1n)**2n*y && d1===(x+1n)**2n*(2n*x-1n)&&d2===(x+1n)*(x-1n+2n*y*y),"triangle formula");
ok(N(y,x,x,x,y,y)===x*x+y*y+x*y*y+x&&N(y,x,x,x,y,y)>0n,"star positivity");starAngles++;
if(x>2n){ok(2n*n*n<d1*d2,"triangle alpha>pi/4");triangles++;}
}
let allocations=0;for(let p=2n;p<=100n;p+=2n)for(let n=5n;n<=21n;n+=2n){let d=12n*p*(n+1n),twok=4n+3n*p;ok(24n*twok<2n*d,"high slot <1/24");allocations++;}
ok(2n*11n*4n+7n<96n,"rational low 11/4 gives 95/96");
console.log(JSON.stringify({counts,states,classes,caps:[old.length,cap2.length,cap3.length],triples,negB,negA,triangles,starAngles,allocations}));
