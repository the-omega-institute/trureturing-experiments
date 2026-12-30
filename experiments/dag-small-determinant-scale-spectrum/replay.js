// All arithmetic below is exact integer/rational arithmetic in bounded replay ranges.
const ok=(p,m)=>{if(!p)throw Error(m)};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const eg=(a,b)=>b?(()=>{let [g,x,y]=eg(b,a%b);return[g,y,x-Math.floor(a/b)*y]})():[a,1,0];
const F=(a,b=1)=>{if(b<0){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
const cmp=(x,y)=>x[0]*y[1]-x[1]*y[0], add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y));
const floor=x=>Math.floor(x[0]/x[1]),ceil=x=>-floor(neg(x)),scale=(x,m)=>mul(x,F(m)),hits=(x,y,m)=>ceil(scale(x,m))<=floor(scale(y,m));
const expected=[[],[],[],[],[3,4],[8,9,10],[10,12,15,16,17,18],[12,20,21,24,25,26,27,28]];
let comparisons=0,holes=0,boxes=0,edges=0,margins=0;
function actual(D,z0,xnum,xden,m,solutions){
 const V=[],E=[],data=[],tot=(weights)=>{let a=Array(V.length).fill(0),third=[0,0,0];E.forEach(([i,j,k],e)=>{a[i]+=weights[e];a[j]+=weights[e];third[k]+=weights[e]});return[a,third]};
 for(let i=0;i<3;i++){
  let col=[-D[0][i]-D[1][i],D[0][i],D[1][i]],plus=[],minus=[];
  col.forEach((v,j)=>{for(let k=0;k<v;k++)plus.push(j);for(let k=0;k< -v;k++)minus.push(j);plus.push(j);minus.push(j)});
  ok(plus.length===minus.length,'lists');let v=V.length,n=plus.length;
  for(let k=0;k<2*n;k++)V.push(k%2);
  for(let k=0;k<n;k++){E.push([v+2*k,v+2*k+1,plus[k]]);data.push([i,1]);E.push([v+(2*k+2)%(2*n),v+2*k+1,minus[k]]);data.push([i,0])}
  if(i){E.push([0,v+1,0]);data.push([-1,0])}
 }
 const law=(x,m)=>data.map(([i,s])=>i<0?m:s?x[i]:m-x[i]);
 let a=tot(law(z0,1)),b=tot(law(xnum,xden));ok(b.flat().every((v,i)=>v===xden*a.flat()[i]),'literal positive and signed target');ok(a.flat().every(v=>v>0)&&law(xnum,xden).every(v=>v>0),'all literal positive');
 for(let z of solutions){let c=tot(law(z,m));ok(c.flat().every((v,i)=>v===m*a.flat()[i]),'actual integral fibre');margins++}
 edges+=E.length;
}
for(let b=1;b<=7;b++){
 let a=[];for(let q=1;q<=b;q++)for(let j=0;j<=q;j++)if(gcd(j,q)===1)a.push(F(j,q));a.sort(cmp);
 let C=Math.max(1,(b-1)*(b-2)),pass=[];
 for(let m=1;m<=C+30;m++){
  let bad=[];for(let i=0;i<a.length-1;i++){let h=hits(a[i],a[i+1],m);comparisons++;if(!h)bad.push(i)}
  if(!bad.length&&m<C)pass.push(m);if(m>=C)ok(!bad.length,'tail');
  if(!bad.length)continue;holes++;
  for(let i of bad){
   let [j,q]=a[i],[k,e]=a[i+1];ok(q*k-e*j===1,'adjacent det');let [gg,u,v]=eg(q,e);ok(gg===1&&u*q+v*e===1,'Bezout');
   let D=[[e,-q,0],[-b*u,-b*v,1]],G=[q,e,b];let minors=[0,1,2].map(i=>{let [r,s]=[0,1,2].filter(x=>x!==i);return Math.abs(D[0][r]*D[1][s]-D[0][s]*D[1][r])});ok(Math.max(...minors)===b&&minors.reduce(gcd)===1,'exact intrinsic cap');
   let mid=mul(add(a[i],a[i+1]),F(1,2)),z0=G.map(g=>-floor(scale(mid,g))),x=G.map((g,l)=>add(F(z0[l]),scale(mid,g)));ok(x.every(t=>cmp(t,F(0))>0&&cmp(t,F(1))<0),'strict midpoint');
   let den=x.reduce((s,t)=>s*t[1]/gcd(s,t[1]),1),num=x.map(t=>t[0]*(den/t[1]));
   let y=D.map(row=>row.reduce((s,g,l)=>s+g*z0[l],0));ok(D.every((row,j)=>row.reduce((s,g,l)=>s+g*num[l],0)===den*y[j]),'own-lattice signed target');
   let sol=[]; // independent brute-force box using first equation to solve second coordinate
   for(let u=0;u<=m;u++){let v0=e*u-m*y[0];if(v0%q)continue;let vv=v0/q;if(vv<0||vv>m)continue;let w=m*y[1]-D[1][0]*u-D[1][1]*vv;if(w>=0&&w<=m)sol.push([u,vv,w])}
   ok(sol.length===0,'literal box hole');actual(D,z0,num,den,m,sol);boxes++;
   // Every grid <= 40 with positive solution is crosschecked with the same literal table.
   for(let M=1;M<=40;M++){let count=0, sols=[];for(let u=0;u<=M;u++){let z=e*u-M*y[0];if(z%q)continue;let v=z/q,w=M*y[1]-D[1][0]*u-D[1][1]*v;if(v>=0&&v<=M&&w>=0&&w<=M){count++;sols.push([u,v,w])}}
    ok((count>0)===hits(a[i],a[i+1],M),'box-grid exact');if(count)actual(D,z0,num,den,M,sols)}
  }
 }
 ok(JSON.stringify(pass)===JSON.stringify(expected[b]),'exact pass list '+b)
}
let triangles=0,parity=0,heights=0,slices=0;
let P=[];for(let x=-3;x<=3;x++)for(let y=-3;y<=3;y++)P.push([x,y]);
for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)for(let k=j+1;k<P.length;k++){
 let T=[P[i],P[j],P[k]],det=(T[1][0]-T[0][0])*(T[2][1]-T[0][1])-(T[1][1]-T[0][1])*(T[2][0]-T[0][0]);if(Math.abs(det)!==1)continue;triangles++;
 for(let m=2;m<=21;m++){let even=T.find(v=>v.every(x=>x%2===0)),v=even?even.map(x=>m*x):m%2===0?T[0].map(x=>m*x):[0,1].map(q=>T[0][q]+T[1][q]+T[2][q]+(m-3)*T[0][q]);ok(v.every(x=>x%2===0),'triangle parity');parity++}
}
for(let a of [1,2,3,6])for(let b of [1,2,3,6])for(let c of [1,2,3,6]){let h=gcd(gcd(a,b),c),d=[a,b,c];if(h===1)ok(d.includes(1)||d.includes(2)&&d.includes(3),'gcd1 coin');else ok(d.includes(h)&&a+b+c-h<=12,'normalized height bound');heights++}
// Terminal polygons from ±3y and 2(x+k y) stripes, independent pairs det 4 or 6.
// Enumerate exact nonempty literal slice and all possible integer-scale 10 witnesses.
for(let L=-8;L<=8;L++)for(let u=-4;u<=4;u++)for(let v=-4;v<=4;v++)for(let k=-3;k<=3;k++){
 let rows=[[0,3,L],[2,2*k,u],[2,2*(k+(v%2===0?0:1)),v]],V=[];
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let p=0;p<=1;p++)for(let q=0;q<=1;q++){
  let [a,b,c]=rows[i],[d,e,f]=rows[j],D=a*e-b*d;if(!D)continue;let x=F((c+p)*e-b*(f+q),D),y=F(a*(f+q)-(c+p)*d,D);
  if(rows.every(([a,b,c])=>{let z=add(scale(x,a),scale(y,b));return cmp(z,F(c))>=0&&cmp(z,F(c+1))<=0})&&!V.some(([X,Y])=>cmp(x,X)===0&&cmp(y,Y)===0))V.push([x,y])
 }
 if(V.length<3||!V.slice(2).some(([x,y])=>cmp(mul(sub(V[1][0],V[0][0]),sub(y,V[0][1])),mul(sub(V[1][1],V[0][1]),sub(x,V[0][0])))!==0))continue;
 if(V.some(v=>v.every(x=>2%x[1]===0)))continue;
 ok(V.every(v=>3%v[1][1]===0),'third endpoints');let Y=V.map(v=>v[1]).sort(cmp);let j=ceil(scale(Y[0],10));ok(j<=floor(scale(Y.at(-1),10)),'10 y slice');
 let lows=[],upps=[];for(let [a,b,c] of rows.slice(1)){lows.push(F(10*c-b*j,a));upps.push(F(10*(c+1)-b*j,a))}
 let lo=lows.sort(cmp).at(-1),hi=upps.sort(cmp)[0];ok(cmp(lo,hi)<=0&&lo[1]===1&&hi[1]===1,'integral x endpoint');slices++;
}
console.log({comparisons,holes,boxes,edges,margins,triangles,parity,heights,slices});
