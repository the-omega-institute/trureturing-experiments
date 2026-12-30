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
for(let a=-1;a<3;a++)for(let b=-1;b<3;b++)for(let c=-1;c<3;c++){let S=[a,b,c],pi=[0,0,0];if(S.every(j=>j<0))continue;let fail=false;S.forEach((j,t)=>{if(j<0)return;if(!C[3*t+j].ok||force[3*t+j].some(i=>S[i/3|0]!==i%3))fail=true;pi[R[t][j]]++;pi[R[t][j+3]]++});if(fail||pi[0]>1||pi[1]>1||pi[2]>2)continue;prior++;count++;states.push({order,S,pi});let cap=0;for(let t=0;t<3;t++)if(S[t]<0){let I=R[t].map((e,i)=>e===2?i:-1).filter(i=>i>=0);ok(I.length===2,"two low slots");cap+=opp[I[0]]===I[1]?2:1}if(2-pi[2]===0?cap===0:2-pi[2]<cap)after++}
counts.push(count)}
ok(prior===5 && counts.join()==="1,0,1,2,0,1" && states.filter(x=>x.S.join()==="-1,-1,0"&&x.pi.join()==="0,0,2").length===3 && states.filter(x=>x.S.join()==="-1,-1,1"&&x.pi.join()==="1,1,0").length===2,"relaxed exact block");

const refr=[1,2,0,3];ok(E.every(([a,b],i)=>R[1][i]===R[0][idx(refr[a],refr[b])]),"true reframing");
ok(refr[2]===0,"low adjacent corner");
let neg=0,all=0;for(let x=2n;x<=60n;x++)for(let y=2n;y<=60n;y++)for(let z=2n;z<=60n;z++){let N=(1n+z)*y*(x+y)-z*(z*z-1n);let [r,a,b,o,c,d]=R[2].map(i=>[x,y,z][i]);ok(N===a*b+c*d+r*a*c+r*b*d-(r*r-1n)*o,"literal N");all++;if(N>=0n)continue;neg++;
ok(z>y,"ordering");ok(x+z*z<2n*(z*z-1n),"cosh base bound");
ok((x+z*y)**2n*(z*z-1n)>(x+z*z)**2n*(y*y-1n),"side monotone");}
ok(2n*17n*2n+3n<72n,"corner 71/72");
console.log(JSON.stringify({states,counts,integerPanels:all,negativeN:neg}));
