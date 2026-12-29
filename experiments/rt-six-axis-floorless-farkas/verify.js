// Exact six-axis floorless price-order and rational Farkas certificate verifier.
const certificates=[...require("./certificates-1.json"),...require("./certificates-2.json")];
const m=6,n=12,patterns=new Map(),p=[0];
function assert(x,m){if(!x)throw Error(m)}
function angleRec(k){if(p.length===m){const S=Array.from({length:m},()=>Array(m).fill(1));let id="";
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){let s=Math.sign(m-(p[j]-p[i]));S[i][j]=S[j][i]=s;id+=s<0?"-":String(s)}patterns.set(id,S);return}
 for(let x=k;x<2*m;x++){p.push(x);angleRec(x+1);p.pop()}}
angleRec(1);
const base=[];for(let code=0;code<3**m;code++){let v=code,o=[];for(let i=0;i<m;i++){let a=v%3;v=Math.floor(v/3);if(a)o.push(i+(a===2?m:0))}
 o.sort((a,b)=>a-b);if(o.length>=3&&o.length<=4&&o.every((x,i)=>(o[(i+1)%o.length]-x+n)%n<m))base.push(o)}
assert(patterns.size===99&&base.length===160,"geometry panels");
const idx=Array.from({length:n},()=>Array(n).fill(-1)),pairs=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i%m!==j%m){idx[i][j]=idx[j][i]=pairs.length;pairs.push([i,j])}
const pairKey=(a,b)=>idx[a][b],N=pairs.length;
const farther=(a,b,c)=>{let x=(b-a+n)%n,y=(c-a+n)%n;return(x<m&&y<m&&x<y)||(x>m&&y>m&&x>y)},det=(i,j)=>(j-i+n)%n<m?1:-1;
const fact=[1];for(let k=1;k<=n;k++)fact.push(fact[k-1]*k);
const certMap=new Map(certificates.map(c=>[c.id+"|"+c.order.join(","),c]));
assert(certMap.size===180,"unique certificates");
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b===0n?abs(a):gcd(b,a%b);
function rat(s){let [a,b]=s.split("/");return [BigInt(a),b===undefined?1n:BigInt(b)]}
function plus(a,b){let x=a[0]*b[1]+b[0]*a[1],y=a[1]*b[1],g=gcd(x,y);return[x/g,y/g]}
function times(a,b){return[a[0]*BigInt(b),a[1]]}
let panels=0,orders=0,nodes=0,dead=0,covered=0,eqTerms=0,ubTerms=0;const usedCert=new Set();
function verifyFarkas(id,order,atoms,req,dot){
 const key=id+"|"+order.join(","),cert=certMap.get(key);assert(cert,"missing exact rational certificate "+key);usedCert.add(key);
 const mandatory=new Set();
 for(let [a,b] of req){const domain=atoms.filter(o=>o.includes(a)&&o.includes(b));assert(domain.length>0,"required domain");
  const triples=domain.map(o=>{const s=new Set();for(let i=0;i<o.length;i++)for(let j=i+1;j<o.length;j++)for(let k=j+1;k<o.length;k++)s.add([o[i],o[j],o[k]].join(","));return s});
  for(let e of triples[0])if(triples.every(s=>s.has(e)))mandatory.add(e)
 }
 const sum=Array.from({length:N+1},()=>[0n,1n]);let rhs=[0n,1n];
 function addRow(coeff,b,mul){for(let [i,c] of coeff){assert(i>=0&&i<=N,"variable index");sum[i]=plus(sum[i],times(mul,c))}rhs=plus(rhs,times(mul,b))}
 for(let [[kind,a,b,c],v] of cert.eq){let mul=rat(v);
  if(kind==="triple"){assert(mandatory.has([a,b,c].join(",")),"unforced triangle");addRow([[pairKey(a,c),1],[pairKey(a,b),-1],[pairKey(b,c),-1]],0,mul)}
  else if(kind==="orthogonal"){assert(dot(a,b)===0,"not orthogonal");addRow([[pairKey(a,b),1]],1,mul)}
  else throw Error("unknown equation");eqTerms++
 }
 for(let [[kind,a,b,c],v] of cert.ub){let mul=rat(v);assert(mul[0]>=0n,"negative inequality multiplier");
  if(kind==="positive"){assert(dot(a,b)>0,"not positive");addRow([[pairKey(a,b),-1],[N,1]],-1,mul)}
  else if(kind==="negativeUpper"){assert(dot(a,b)<0,"not negative");addRow([[pairKey(a,b),1],[N,1]],1,mul)}
  else if(kind==="negativeLower"){assert(dot(a,b)<0,"not negative");addRow([[pairKey(a,b),-1],[N,1]],0,mul)}
  else if(kind==="monotone"){assert(farther(a,b,c),"not same semicircle ordered");addRow([[pairKey(a,c),1],[pairKey(a,b),-1],[N,1]],0,mul)}
  else throw Error("unknown inequality");ubTerms++
 }
 assert(rhs[0]<0n&&sum.every(x=>x[0]>=0n),"Farkas certificate invalid "+key);
}
for(let [id,S] of patterns){
 const dot=(i,j)=>S[i%m][j%m]*((i<m)===(j<m)?1:-1);
 const req=pairs.filter(([a,b])=>dot(a,b)!==0);
 const atoms=[];
 function perm(rest,o){if(!rest.length){if(o.length===4&&det(o[0],o[1])!==det(o[2],o[3]))return;atoms.push(o);return}
  for(let j=0;j<rest.length;j++){let k=rest[j],ok=true;for(let x=0;x<o.length;x++)for(let y=x+1;y<o.length;y++){let a=o[x],b=o[y],l=dot(a,b),r=dot(b,k),z=dot(a,k);if(z<Math.max(l,r)||(l>=0&&r>=0&&z<=0)||farther(a,b,k)||farther(k,b,a)||(z===0&&(l===0||r===0)))ok=false}
  if(ok)perm(rest.filter((_,i)=>i!==j),[...o,k])}
 }
 for(let p of base)perm(p,[]);
 // Every label is a singleton: each candidate actual atom order is a
 // subsequence constraint on the global order.
 const domains=req.map(([a,b])=>atoms.filter(o=>o.includes(a)&&o.includes(b)).map(o=>{
  const pred=Array(n).fill(0);let seen=0;for(let i of o){pred[i]=seen;seen|=1<<i}return pred
 }));
 panels++;
 let panelCovered=0,panelOrders=0;
 if(domains.some(a=>!a.length)){covered+=fact[n]/2;dead++;continue}
 let path=[];
 function dfs(mask,domains){nodes++;if(mask===(1<<n)-1){const rank=Array(n);path.forEach((x,i)=>rank[x]=i);
  const compatible=atoms.filter(o=>o.every((x,i)=>i===0||rank[o[i-1]]<rank[x]));
  verifyFarkas(id,path,compatible,req,dot);orders++;panelOrders++;return}
 for(let k=0;k<n;k++)if(!(mask>>k&1)){
  // Global antipodal relabeling preserves every floorless constraint.
  if(k===m&&!(mask&1))continue;
  let next=[],ok=true;for(let ar of domains){let v=ar.filter(a=>(a[k]&mask)===a[k]);if(!v.length){ok=false;break}next.push(v)}
  if(ok){path.push(k);dfs(mask|1<<k,next);path.pop()}else{dead++;const used=mask|1<<k;panelCovered+=fact[n-path.length-1]/((used&1)===0?2:1)}
 }}
 dfs(0,domains);
 assert(panelCovered+panelOrders===fact[n]/2,"exact price order coverage "+id);
 covered+=panelCovered;
}
assert(usedCert.size===180&&orders===180&&covered+orders===99*fact[n]/2,"all orders and exact certificates covered");
console.log(JSON.stringify({panels,orders,nodes,dead,covered,certifiedOrders:usedCert.size,eqTerms,ubTerms,survivors:0}));
