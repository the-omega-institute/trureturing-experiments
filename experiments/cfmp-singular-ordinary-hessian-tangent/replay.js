const labels=[[0,1,2,3,4,5],[0,1,2,6,4,5],[7,1,2,6,4,8],[7,1,2,9,4,5],[10,1,11,9,4,8],[10,1,2,3,4,5],[0,1,11,3,4,8],[0,1,2,6,4,5],[7,1,2,6,4,8],[7,1,11,9,4,5],[10,1,2,9,4,5],[10,1,2,3,4,5],[0,1,2,3,4,5],[0,1,2,6,4,8],[7,1,11,6,4,5],[7,1,11,9,4,5],[10,1,11,9,4,8],[10,1,2,3,4,5],[0,1,2,3,4,5],[0,1,2,6,4,8],[7,1,2,6,4,8],[7,1,11,9,4,5],[10,1,2,9,4,8],[10,1,2,3,4,8],[0,1,2,3,4,5],[0,1,2,6,4,5],[7,1,2,6,4,5],[7,1,11,9,4,8],[10,1,11,9,4,5],[10,1,2,3,4,5],[0,1,2,3,4,5],[0,1,11,6,4,8],[7,1,2,6,4,5],[7,1,11,9,4,5],[10,1,2,9,4,5],[10,1,11,3,4,5]];
const edges=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]];
function assert(b){if(!b)throw Error("fail")}
function det(A){let n=A.length;if(n===0)return 1n;let z=0n;for(let j=0;j<n;j++)z+=(j%2?-1n:1n)*A[0][j]*det(A.slice(1).map(row=>row.filter((_,k)=>k!==j)));return z}
function rank(A){A=A.map(r=>r.slice());let k=0;for(let j=0;j<A[0].length&&k<A.length;j++){let i=A.findIndex((r,i)=>i>=k&&r[j]!==0n);if(i<0)continue;[A[k],A[i]]=[A[i],A[k]];for(let i=k+1;i<A.length;i++){let b=A[i][j],a=A[k][j];if(b)for(let l=j;l<A[i].length;l++)A[i][l]=a*A[i][l]-b*A[k][l]}k++}return k}
let M=new Set([0,3,6]),x=Array(12).fill(2n);x[3]=x[6]=17n;
let normal=[],frozen=new Set(),b=0,o=0,strict=0,anchorCount=0,markNorm=[];
for(let row of labels){let G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:0n));
for(let [i,[u,v]] of edges.entries())G[u][v]=G[v][u]=-x[row[i]];
let D=-det(G);if(row.every(e=>!M.has(e))){assert(D===135n);o++;row.forEach(e=>frozen.add(e));continue}
assert(D===0n);b++;
let a=Array(12).fill(0n);for(let [i,[u,v]] of edges.entries()){let c=det(G.filter((_,j)=>j!==u).map(r=>r.filter((_,j)=>j!==v)))*((u+v)%2?-1n:1n);a[row[i]]+=2n*c}
normal.push(a);let h=[a[0],a[3],a[6]];markNorm.push(h);assert(h.some(v=>v<0n)&&h.every(v=>v<=0n));let r=-a.reduce((z,v,i)=>z+v*(x[i]-1n),0n);assert(r>=48n);strict++;
if(h.filter(v=>v!==0n).length===1)anchorCount++}
assert(o===12&&b===24&&frozen.size===9);assert(rank(markNorm)===3);
console.log(JSON.stringify({ordinary:o,boundary:b,ordinaryOwners:frozen.size,markedKernel:12-frozen.size,normalRank:rank(normal),markRestrictionRank:rank(markNorm),tangentDimension:12-rank(normal),strict,anchorCount}));
