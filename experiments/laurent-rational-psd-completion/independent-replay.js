const result=(()=>{
const p=(a,b=0)=>[a,b], add=(x,y)=>[x[0]+y[0],x[1]+y[1]], neg=x=>[-x[0],-x[1]], mul=(x,y)=>[x[0]*y[0]+5*x[1]*y[1],x[0]*y[1]+x[1]*y[0]], eq=(x,y)=>x[0]===y[0]&&x[1]===y[1], sum=a=>a.reduce(add,p(0)), t=p(0,1), n=x=>p(x);
const partial=[
[1,null,0,0,0,0,1,null,null],
[null,5,0,0,0,0,null,5,5],
[0,0,3,null,1,1,4,null,-1],
[0,0,null,3,1,1,null,-3,-1],
[0,0,1,1,3,null,4,-1,null],
[0,0,1,1,null,3,null,-1,-3],
[1,null,4,null,4,null,9,1,3],
[null,5,null,-3,-1,-1,1,8,6],
[null,5,-1,-1,null,-3,3,6,8]];
const B=[
[n(1),t,n(0),n(0),n(0),n(0)],
[t,n(5),n(0),n(0),n(0),n(0)],
[n(0),n(0),n(3),add(t,n(-2)),n(1),n(1)],
[n(0),n(0),add(t,n(-2)),n(3),n(1),n(1)],
[n(0),n(0),n(1),n(1),n(3),add(t,n(-4))],
[n(0),n(0),n(1),n(1),add(t,n(-4)),n(3)]];
const CO=[[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,1,0,0,0],[0,0,0,1,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1],[1,0,1,0,1,0],[0,1,0,-1,0,0],[0,1,0,0,0,-1]];
function gram(a,b,G){let out=p(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)out=add(out,mul(p(a[i]*b[j]),G[i][j]));return out}
const G=CO.map(a=>CO.map(b=>gram(a,b,B)));
let actual=0,missing=0;for(let i=0;i<9;i++)for(let j=i;j<9;j++){if(partial[i][j]!==partial[j][i])throw Error("asym");let g=G[i][j];if(partial[i][j]===null){if(g[1]===0)throw Error("unspecified rational");missing++;}else{if(!eq(g,n(partial[i][j])))throw Error("specified mismatch");actual++;}}
if(actual!==35||missing!==10)throw Error("counts");
const relations=[[-1,0,-1,0,-1,0,1,0,0],[0,-1,0,1,0,0,0,1,0],[0,-1,0,0,0,1,0,0,1]];
let terms=0;for(let a of relations){let z=0;for(let i=0;i<9;i++)for(let j=0;j<9;j++)if(a[i]*a[j]){if(partial[i][j]===null)throw Error("residual uses missing");z+=a[i]*a[j]*partial[i][j];terms++}if(z!==0)throw Error("residual not zero");}
// Take nonnormalized Walsh basis to avoid introducing sqrt2; congruence by invertible rational matrix.
const T=[[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,1,1,0,0],[0,0,0,0,1,1],[0,0,1,-1,0,0],[0,0,0,0,1,-1]];
const H=T.map(a=>T.map(b=>gram(a,b,B)));
const expected=[
[n(1),t,n(0),n(0),n(0),n(0)],[t,n(5),n(0),n(0),n(0),n(0)],
[n(0),n(0),p(2,2),n(4),n(0),n(0)],[n(0),n(0),n(4),p(-2,2),n(0),n(0)],
[n(0),n(0),n(0),n(0),p(10,-2),n(0)],[n(0),n(0),n(0),n(0),n(0),p(14,-2)]];
if(H.some((row,i)=>row.some((x,j)=>!eq(x,expected[i][j]))))throw Error("congruence");
for(let i of [0,2])if(!eq(mul(H[i][i],H[i+1][i+1]),mul(H[i][i+1],H[i+1][i])))throw Error("rank1");
return {actual,missing,terms,zeroNorms:relations.length,rank:4,full:G,congruence:H};

})();
console.log(JSON.stringify(result));
