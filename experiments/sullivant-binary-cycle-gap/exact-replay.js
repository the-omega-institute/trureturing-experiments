"use strict";
function finite_table_replay(){
function graph(n,edges,cycles){return {n,edges,cycles};}
function cyc(n){return graph(n,Array.from({length:n},(_,i)=>[i,(i+1)%n]),[Array.from({length:n},(_,i)=>i)]);}
function marg(g,rows){let a=Array(g.n).fill(0),r=Array(g.edges.length).fill(0); for(let b of rows){for(let i=0;i<g.n;i++)a[i]+=(b>>i)&1;for(let j=0;j<r.length;j++){let [v,w]=g.edges[j];r[j]+=((b>>v)&1)*((b>>w)&1)}}return [a,r]}
function bounds(g,N,a,r,cactus=true){let [num,den]=[N,1];function cap(x,y=1){if(x*den<num*y){num=x;den=y}}let deg=Array(g.n).fill(0),d=[];g.edges.forEach(([v,w],e)=>{deg[v]++;deg[w]++;cap(N-a[v]-a[w]+r[e]);d.push(a[v]+a[w]-2*r[e])});deg.forEach((x,i)=>{if(!x)cap(N-a[i])});for(let c of g.cycles){let dd=c.map(e=>d[e]).sort((a,b)=>b-a),tot=dd.reduce((x,y)=>x+y,0),s=0;for(let i=0;i<dd.length;i++){s+=dd[i];if(i>=2&&i%2===0)cap(N*i-(2*s-tot),i)}} let lo=Math.max(0,N-a.reduce((x,y)=>x+y,0)+r.reduce((x,y)=>x+y,0)-g.cycles.reduce((x,c)=>x+Math.min(...c.map(e=>r[e])),0));return [Math.floor(num/den),lo,num,den]}
function enumerate(g,maxN,cactus=true){let tables=0,fibres=0;for(let N=0;N<=maxN;N++){let map=new Map();function go(rows,start){if(rows.length===N){tables++;let [a,r]=marg(g,rows),key=a.join(',')+'|'+r.join(','),z=rows.filter(x=>!x).length,old=map.get(key);if(old){old[0]|=1<<z}else map.set(key,[1<<z,a,r]);return;}for(let i=start;i<(1<<g.n);i++)go([...rows,i],i);}go([],0);fibres+=map.size;for(let [mask,a,r] of map.values()){let [hi,lo]=bounds(g,N,a,r,cactus);if((31-Math.clz32(mask))!==hi)throw Error('upper '+g.n);if(cactus){let expected=0;for(let z=lo;z<=hi;z++)expected|=1<<z;if(mask!==expected)throw Error('lower '+g.n);}}}return {tables,fibres}}
let out=[];for(let n=3;n<=7;n++)out.push({graph:'C'+n,...enumerate(cyc(n),n<7?3:2)});
out.push({graph:'bowtie',...enumerate(graph(5,[[0,1],[1,2],[2,0],[0,3],[3,4],[4,0]],[[0,1,2],[3,4,5]]),3)});
out.push({graph:'triangle-bridge-square',...enumerate(graph(7,[[0,1],[1,2],[2,0],[2,3],[3,4],[4,5],[5,6],[6,3]],[[0,1,2],[4,5,6,7]]),2)});
out.push({graph:'theta_K23',...enumerate(graph(5,[[0,2],[1,2],[0,3],[1,3],[0,4],[1,4]],[[0,1,2,3],[0,1,4,5],[2,3,4,5]]),3,false)});
return out;


}

function cycle_descent_replay(){
function repeat(n){let full=(1<<n)-1;function bits(b,i){return (b>>((i+n)%n))&1}function runs(b){let out=[];for(let i=0;i<n;i++)if(bits(b,i)&&!bits(b,i-1)){let x=0,j=i;while(bits(b,j)){x|=1<<(j%n);j++}out.push({start:i,end:(j-1)%n,mask:x})}return out}
function marginal(rows){let a=Array(n).fill(0),r=Array(n).fill(0);for(let row of rows)for(let i=0;i<n;i++){a[i]+=bits(row,i);r[i]+=bits(row,i)*bits(row,i+1)}return [a,r]}
let tables=0,splits=0,covers=0,privateZeros=0;
function test(rows){tables++;let [a,r]=marginal(rows),L=Math.max(0,rows.length-a.reduce((x,y)=>x+y,0)+r.reduce((x,y)=>x+y,0)-Math.min(...r));while(rows.filter(x=>x===0).length>L){let old=rows.filter(x=>x===0).length,key=JSON.stringify(marginal(rows));let k=rows.findIndex(b=>b!==full&&runs(b).length>1);if(k>=0){let b=rows[k],s=runs(b)[0].mask;rows.splice(k,1,s);rows.splice(rows.indexOf(0),1,b^s);splits++}else{
let selections=[];for(let i=0;i<rows.length;i++){let b=rows[i];if(b&&b!==full){let run=runs(b)[0],es=[];for(let e=0;e<n;e++)if(bits(b,e)&&bits(b,e+1))es.push(e);selections.push({i,es,...run})}}
let cov=Array(n).fill(0);for(let s of selections)for(let e of s.es)cov[e]++;if(cov.some(x=>x===0))throw Error('not covered '+n+' '+rows);
for(let j=selections.length-1;j>=0;j--){let s=selections[j];if(s.es.every(e=>cov[e]>=2)){for(let e of s.es)cov[e]--;selections.splice(j,1)}}
if(selections.length<2)throw Error('minimal count');let zeros=cov.filter(x=>x===1).length;if(zeros<2)throw Error('private edges');privateZeros+=zeros;
let starts=Array(n).fill(0),ends=Array(n).fill(0);for(let s of selections){starts[s.start]++;ends[s.end]++}let flow=cov.map(x=>x-1),cut=flow.indexOf(0),active=[],out=[];
for(let j=1;j<=n;j++){let v=(cut+j)%n;for(let p=0;p<starts[v];p++)active.push(j);for(let p=0;p<ends[v];p++){if(!active.length)throw Error('bad end');let s=active.shift(),b=0;for(let w=s;w<=j;w++)b|=1<<((cut+w)%n);if(b===full)throw Error('full residual');out.push(b)}if(active.length!==flow[v])throw Error('bad flow')}
if(out.length!==selections.length)throw Error('path count');for(let s of selections.sort((a,b)=>b.i-a.i))rows.splice(s.i,1);rows.splice(rows.indexOf(0),1);rows.push(...out,full);covers++}
if(JSON.stringify(marginal(rows))!==key||rows.filter(x=>!x).length!==old-1)throw Error('marginal/step');}
}
for(let i=0;i<=full;i++)for(let j=i;j<=full;j++)test([0,i,j]);
if(n<=6)for(let i=0;i<=full;i++)for(let j=i;j<=full;j++)for(let k=j;k<=full;k++)test([0,i,j,k]);
return {n,tables,splits,covers,privateZeros}}
return Array.from({length:7},(_,i)=>repeat(i+3));


}

function cycle_sharp_replay(){
let panels=0,edgeChecks=0,vertexChecks=0,gaps=0;
for(let n=5;n<=80;n++)for(let q=2;q<=Math.floor((n-1)/2);q++){
 let m=2*q+1,block=v=>Math.min(v,m-1), color=v=>v===m-1?2:v%2;
 let I=Array.from({length:3},(_,c)=>Array.from({length:n},(_,v)=>+(color(block(v))===c)));
 let R=Array.from({length:m},(_,s)=>Array.from({length:n},(_,v)=>+Array.from({length:q},(_,j)=>(2*j+s)%m).includes(block(v))));
 R.push(...Array.from({length:q-1},()=>Array(n).fill(0)));
 if(R.length!==3*q)throw Error('N');
 let d=[];for(let v=0;v<n;v++){
 if(R.reduce((a,b)=>a+b[v],0)!==q*I.reduce((a,b)=>a+b[v],0))throw Error('a');vertexChecks++;
 let w=(v+1)%n;
 for(let x=0;x<=1;x++)for(let y=0;y<=1;y++){if(R.reduce((a,b)=>a+ +(b[v]===x&&b[w]===y),0)!==q*I.reduce((a,b)=>a+ +(b[v]===x&&b[w]===y),0))throw Error('edge');edgeChecks++}
 d.push(I.reduce((a,b)=>a+(b[v]^b[w]),0));
 }
 let num=3,den=1; let cap=(x,y=1)=>{if(x*den<num*y){num=x;den=y}};
 for(let v=0;v<n;v++)cap(I.reduce((a,b)=>a+ +(b[v]===0&&b[(v+1)%n]===0),0));
 d.sort((a,b)=>b-a);let tot=d.reduce((a,b)=>a+b,0),s=0;
 for(let i=0;i<n;i++){s+=d[i];if(i>=2&&i%2===0)cap(3*i-2*s+tot,i)}
 if(num*q!==(q-1)*den)throw Error('U');
 for(let k=1;k<=q;k++){if((k*(q-1))%q!==(q-k)%q)throw Error('gap'); gaps++}
 panels++;
}
return {panels,edgeChecks,vertexChecks,gaps}


}

console.log('finite_table_replay',JSON.stringify(finite_table_replay()));
console.log('cycle_descent_replay',JSON.stringify(cycle_descent_replay()));
console.log('cycle_sharp_replay',JSON.stringify(cycle_sharp_replay()));
