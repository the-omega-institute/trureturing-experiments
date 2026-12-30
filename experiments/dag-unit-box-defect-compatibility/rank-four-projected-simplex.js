const P=Array.from({length:81},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/3**(3-j))%3));
function d3(a,b,c,idx){let[i,j,k]=idx;return a[i]*(b[j]*c[k]-b[k]*c[j])-a[j]*(b[i]*c[k]-b[k]*c[i])+a[k]*(b[i]*c[j]-b[j]*c[i])}
const diff=(a,b)=>a.map((x,i)=>x-b[i]),axes=[[1,2,3],[0,2,3],[0,1,3],[0,1,2]];
function cross(a,b,c){return axes.map((idx,k)=>(k%2?-1:1)*d3(a,b,c,idx))}
function projMax(a,b,c,d){return Math.max(...cross(diff(b,a),diff(c,a),diff(d,a)).map(Math.abs))}
let count=0,raw=[0,0,0,0],good=[0,0,0,0],first=[];let K=[17,19,21,23];
for(let a=0;a<77;a++)for(let b=a+1;b<78;b++)for(let c=b+1;c<79;c++)for(let d=c+1;d<80;d++){let n=cross(diff(P[b],P[a]),diff(P[c],P[a]),diff(P[d],P[a]));let off=n.reduce((s,v,i)=>s+v*P[a][i],0),pmax=Math.max(...n.map(Math.abs));for(let e=d+1;e<81;e++){count++;let v=Math.abs(n.reduce((s,x,i)=>s+x*P[e][i],0)-off),i=K.indexOf(v);if(i<0)continue;raw[i]++;if(2*pmax>v)continue;let W=[P[a],P[b],P[c],P[d],P[e]],ok=true;for(let z=0;z<4;z++){let Q=W.filter((_,k)=>k!==z);if(2*projMax(...Q)>v){ok=false;break}}if(ok){good[i]++;if(!first[i])first[i]=W}}}
if(count!==25621596||JSON.stringify(raw)!=='[12288,5952,3264,1152]'||JSON.stringify(good)!=='[2304,1920,3264,1152]')throw Error(JSON.stringify({count,raw,good}));console.log('PASS independently enumerated padded rank-four projected simplices',count,raw,good,first);
