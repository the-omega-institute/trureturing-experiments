// Independent exact finite replay: full permutations, suffix order, no dominance elimination.
const ck=(x,m)=>{if(!x)throw Error(m)};
let angular=new Map;
for(let mask=0;mask<512;mask++){let x=[0];for(let j=1;j<=9;j++)if(mask>>(j-1)&1)x.push(j);if(x.length!==5)continue;
 let signs="",A=Array.from({length:10},(_,i)=>Array.from({length:10},(_,j)=>{let d=Math.abs((x[i%5]+10*(i>=5))-(x[j%5]+10*(j>=5)))%20;return Math.sign(5-Math.min(d,20-d))}));for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)signs+=A[i][j]+",";angular.set(signs,A)}
let supports=[],perm=[];
function permutations(a){if(a.length===0)return [[]];let out=[];for(let i=0;i<a.length;i++)for(let b of permutations(a.filter((_,j)=>j!==i)))out.push([a[i],...b]);return out}
for(let m=0;m<1024;m++){let a=[];for(let i=0;i<10;i++)if(m>>i&1)a.push(i);if(a.length<3||a.some(i=>m>>((i+5)%10)&1))continue;let gap=Math.max(...a.map((i,j)=>(a[(j+1)%a.length]-i+10)%10));if(gap>=5)continue;supports.push(a);perm.push(...permutations(a))}
ck(angular.size===41&&supports.length===82,"angle/support");
let panels=0,atoms=0,elig=0,initial=0,visited=0,covered=0,dead=0,surv=0;
let fact=[1];for(let i=1;i<=10;i++)fact[i]=fact[i-1]*i;
for(let A of angular.values()){
 let edges=[];
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(i%5!==j%5&&A[i][j]===-1){
  let u=(i+5)%10,v=(j+5)%10,d=Math.abs(i-v);if(Math.min(d,10-d)!==1)continue;if(i*10+j>Math.min(u,v)*10+Math.max(u,v))continue;edges.push([[i,j],[u,v]])
 }
 for(let state=0;state<3**edges.length;state++){
  panels++;let C=A.map(row=>row.slice()),q=state;
  for(let e of edges){let v=q%3;q=Math.floor(q/3);if(v){let [i,j]=e[v-1];C[i][j]=C[j][i]=-2}}
  let D=0,O=[];
  for(let a of supports)if(a.length===3)for(let i of a){let [j,k]=a.filter(x=>x!==i);if(C[i][j]===-1&&C[i][k]===-1&&C[j][k]===-2){D|=1<<i;O.push([i,j,k,i],[i,k,j,i])}}
  for(let i=0;i<10;i++)if(D>>i&1)elig++;
  for(let o of perm){let good=true;for(let i=0;i<o.length&&good;i++)for(let j=i+1;j<o.length&&good;j++)for(let k=j+1;k<o.length;k++){
   let a=C[o[i]][o[j]],b=C[o[j]][o[k]],c=C[o[i]][o[k]];if(c<a||c<b||(a>=0&&b>=0&&c!==1)||(a===-2&&c!==b)||(b===-2&&c!==a)){good=false;break}
  }if(good)O.push(o)}
  atoms+=O.length;
  let req=[];
  for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(i%5!==j%5&&C[i][j]!==-2&&A[i][j]!==0){
   let cur=[];for(let o of O){if(!o.includes(i)||!o.includes(j))continue;let pred=Array(10).fill(0),seen=0;for(let k of o){if(!(seen>>k&1)&&(k===i||k===j||!(D>>k&1)))pred[k]=seen;seen|=1<<k}cur.push(pred)}
   req.push([...new Map(cur.map(x=>[x.join(','),x])).values()])
  }
  if(req.some(x=>!x.length)){initial++;dead++;covered+=fact[10];continue}
  function suffix(used,depth,dom){visited++;if(depth===10){surv++;return}
   for(let k=0;k<10;k++)if(!(used>>k&1)){let next=dom.map(x=>x.filter(y=>{if(y[k]&used)return false;for(let a=0;a<10;a++)if(a!==k&&!(used>>a&1)&&(y[a]>>k&1))return false;return true}));if(next.some(x=>!x.length)){dead++;covered+=fact[9-depth];continue}suffix(used|1<<k,depth+1,next)}
  }
  suffix(0,0,req)
 }
}
ck(surv===0&&covered===panels*fact[10],"complete");
console.log("PASS",{angular:angular.size,supports:supports.length,perms:perm.length,panels,atoms,elig,initial,visited,dead,covered,surv});