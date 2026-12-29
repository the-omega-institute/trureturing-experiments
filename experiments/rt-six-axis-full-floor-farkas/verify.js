// Exact full six-axis reciprocal price/log-gain exclusion.
// No floating point optimizer; sparse rational certificates supplied as JSON.
const certificates=[...require("./floor-certificates-1.json"),...require("./floor-certificates-2.json")];
const m=6,n=12,fact=[1];for(let i=1;i<=n;i++)fact.push(fact[i-1]*i);
function assert(x,m){if(!x)throw Error(m)}
const patterns=new Map();let pos=[0];
function angleRec(k){if(pos.length===m){let id="",S=Array.from({length:m},()=>Array(m).fill(1));for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){let s=Math.sign(m-(pos[j]-pos[i]));S[i][j]=S[j][i]=s;id+=s<0?"-":String(s)}patterns.set(id,S);return}for(let x=k;x<2*m;x++){pos.push(x);angleRec(x+1);pos.pop()}}
angleRec(1);
const base=[];for(let code=0;code<3**m;code++){let p=[],v=code;for(let i=0;i<m;i++){let a=v%3;v=Math.floor(v/3);if(a)p.push(i+(a===2?m:0))}p.sort((a,b)=>a-b);if(p.length>=3&&p.length<=4&&p.every((x,i)=>(p[(i+1)%p.length]-x+n)%n<m))base.push(p)}
assert(patterns.size===99&&base.length===160,"geometry");
const canonical=new Map();let physicalPanels=0;
for(let [id,S] of patterns){
 const dot=(i,j)=>S[i%m][j%m]*((i<m)===(j<m)?1:-1);
 let eligible=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(dot(i,j)!==0){let b=dot(i,j)>0?j+m:j,d=Math.abs(i-(b+m)%n);if(d===1||d===n-1)eligible.push([[i,b],[i+m,(b+m)%n]])}
 for(let code=0;code<3**eligible.length;code++){let c=code,F=Array.from({length:n},()=>Array(n).fill(false)),edges=[];for(let e of eligible){let z=c%3;c=Math.floor(c/3);if(z){let [a,b]=e[z-1];F[a][b]=F[b][a]=true;edges.push([a,b])}}
  let cat=Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>F[a][b]?"f":dot(a,b)<0?"-":dot(a,b)===0?"0":"1"));
  let key=null;for(let s=0;s<n;s++)for(let d of [1,-1]){let k="";for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)k+=cat[(s+d*i+n)%n][(s+d*j+n)%n];if(key===null||k<key)key=k}
  if(!canonical.has(key))canonical.set(key,{id,S,code,edges,orbit:0});canonical.get(key).orbit++;physicalPanels++
 }
}
assert(physicalPanels===66339&&canonical.size===2924,"dihedral floor panel coverage");
const certKey=(id,edges)=>id+"|"+edges.map(e=>e.slice().sort((a,b)=>a-b).join(",")).sort().join(";");
const certMap=new Map(certificates.map(c=>[certKey(c.id,c.edges),c.certs]));
assert(certMap.size===45,"certificate panel count");
const usedPanels=new Set(),usedCerts=new Set();let checkedTerms=0,checkedEqTerms=0,checkedUbTerms=0;
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b===0n?abs(a):gcd(b,a%b);
function rat(s){let [a,b]=s.split("/");return[BigInt(a),b===undefined?1n:BigInt(b)]}
function plus(a,b){let x=a[0]*b[1]+b[0]*a[1],y=a[1]*b[1],g=gcd(x,y);return[x/g,y/g]}
function times(a,b){return[a[0]*BigInt(b),a[1]]}
const logIdx=Array.from({length:n},()=>Array(n).fill(-1)),logPairs=[];for(let i=0;i<n;i++)for(let j=i;j<n;j++)if(i===j||i%m!==j%m){logIdx[i][j]=logIdx[j][i]=logPairs.length;logPairs.push([i,j])}
const N=logPairs.length;
const opp=i=>(i+m)%n;
const farther=(a,b,c)=>{let x=(b-a+n)%n,y=(c-a+n)%n;return(x<m&&y<m&&x<y)||(x>m&&y>m&&x>y)};
function validateCertificate(cert,cat){
 const sum=Array.from({length:N+1},()=>[0n,1n]),tri=[];let rhs=[0n,1n];
 function addRow(coeff,b,v){for(let [i,c] of coeff){assert(i>=0&&i<=N,"variable index");sum[i]=plus(sum[i],times(v,c))}rhs=plus(rhs,times(v,b))}
 for(let [[kind,a,b,c],v] of cert.eq){let z=rat(v);
  if(kind==="triple"){tri.push([a,b,c].join(","));addRow([[logIdx[a][c],1],[logIdx[a][b],-1],[logIdx[b][c],-1]],0,z)}
  else if(kind==="orthogonal"){assert(cat(a,b)===0,"orthogonal equation");addRow([[logIdx[a][b],1]],1,z)}
  else if(kind==="floor"){assert(cat(a,b)===-2,"floor equation");addRow([[logIdx[a][b],1]],0,z)}
  else if(kind==="diagEqual"){assert(a%m!==b%m&&cat(opp(a),b)===-2,"diagonal floor equality");addRow([[logIdx[a][b],1],[logIdx[a][a],-1]],0,z)}
  else throw Error("unknown eq "+kind);checkedEqTerms++
 }
 for(let [[kind,a,b,c],v] of cert.ub){let z=rat(v);assert(z[0]>=0n,"negative inequality multiplier");
  if(kind==="positive"){assert(cat(a,b)>0,"positive bound");addRow([[logIdx[a][b],-1],[N,1]],-1,z)}
  else if(kind==="negativeUpper"){assert(cat(a,b)===-1,"strict negative upper");addRow([[logIdx[a][b],1],[N,1]],1,z)}
  else if(kind==="negativeLower"){assert(cat(a,b)===-1,"strict negative lower");addRow([[logIdx[a][b],-1],[N,1]],0,z)}
  else if(kind==="monotone"){assert(a%m!==b%m&&a%m!==c%m&&farther(a,b,c),"radial monotonic comparison");addRow([[logIdx[a][c],1],[logIdx[a][b],-1],[N,1]],0,z)}
  else if(kind==="diagStrict"){assert(a%m!==b%m&&cat(opp(a),b)!==-2,"strict radial diagonal");addRow([[logIdx[a][b],1],[logIdx[a][a],-1],[N,1]],0,z)}
  else throw Error("unknown ub "+kind);checkedUbTerms++
 }
 assert(rhs[0]<0n&&sum.every(x=>x[0]>=0n),"invalid exact rational Farkas certificate");
 return tri;
}
function analyze(S,codeOnly,rep){
 const dot=(i,j)=>i===j?1:S[i%m][j%m]*((i<m)===(j<m)?1:-1);
 const pairIndex=Array.from({length:n},()=>Array(n).fill(-1));let pairs=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){pairIndex[a][b]=pairIndex[b][a]=pairs.length;pairs.push([a,b])}
 const pn=pairs.length,bit=(a,b)=>1n<<BigInt(pairIndex[a][b]);
 const eligible=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(dot(i,j)!==0){let b=dot(i,j)>0?j+m:j,d=Math.abs(i-(b+m)%n);if(d===1||d===n-1)eligible.push([[i,b],[i+m,(b+m)%n]])}
 const must= pairs.reduce((mask,[a,b],i)=>a%m!==b%m&&dot(a,b)!==0?mask|(1n<<BigInt(i)):mask,0n);
 const potential=eligible.flat().reduce((mask,[a,b])=>mask|bit(a,b),0n);
 const prep=o=>{let p=Array(n).fill(0),seen=0,pairMask=0n,cl=[];for(let a of o){if(!(seen>>a&1)){p[a]=seen;for(let b of cl)pairMask|=bit(a,b);cl.push(a)}seen|=1<<a}return{p,pairMask,cl}};
 const farther=(a,b,c)=>{let x=(b-a+n)%n,y=(c-a+n)%n;return (x<m&&y<m&&x<y)||(x>m&&y>m&&x>y)};
 const signOrders=[];
 function permute(rest,o){if(!rest.length){if(o.length===4){const d=(i,j)=>(j-i+n)%n<m?1:-1;if(d(o[0],o[1])!==d(o[2],o[3]))return}let a=prep(o);a.o=o;signOrders.push(a);return}for(let j=0;j<rest.length;j++){let k=rest[j],ok=true;for(let x=0;x<o.length;x++)for(let y=x+1;y<o.length;y++){let l=dot(o[x],o[y]),r=dot(o[y],k),z=dot(o[x],k);if(z<Math.max(l,r)||(l>=0&&r>=0&&z<=0)||farther(o[x],o[y],k)||farther(k,o[y],o[x])||(o.length===4&&z===0&&(l===0||r===0)))ok=false}if(ok)permute(rest.filter((_,i)=>i!==j),[...o,k])}}
 for(let p of base)permute(p,[]);
 const dup=[];for(let p of base)if(p.length===3)for(let a of p){let [b,c]=p.filter(x=>x!==a);if(dot(a,b)<0&&dot(a,c)<0&&dot(b,c)<0&&(potential&bit(b,c))){for(let [x,y] of [[b,c],[c,b]]){let r=prep([a,x,y,a]);r.o=[a,x,y,a];r.d=a;r.need=bit(b,c);r.forbid=bit(a,b)|bit(a,c);dup.push(r)}}}
 let floorPanels=0,empty=0,pass=0,nodes=0,nonempty=0,sample=null,orders=[],covered=0,dead=0,certified=0;const pkey=certKey(rep.id,rep.edges);let checked=null;
 function solve(floor){const required=must&~floor;let enabled=[],dupMask=0,coverage=0n;
  for(let a of dup)if((floor&a.need)&&!(floor&a.forbid)){enabled.push(a);dupMask|=1<<a.d;coverage|=a.pairMask}
  for(let a of signOrders){
    let f=floor&a.pairMask;if(a.o.length===4&&f)continue; if(!f&&a.o.length===3){let[i,j,k]=a.o;if(dot(i,k)===0&&(dot(i,j)===0||dot(j,k)===0))continue}
    if(f){let [i,j,k]=a.o,x=(floor&bit(i,j))?-2:dot(i,j),y=(floor&bit(j,k))?-2:dot(j,k),z=(floor&bit(i,k))?-2:dot(i,k);
      if(z<Math.max(x,y)||(x>=0&&y>=0&&z<=0)||(x===-2&&z!==y)||(y===-2&&z!==x))continue}
    enabled.push(a);coverage|=a.pairMask
  }
  if((coverage&required)!==required){empty++;dead++;covered+=fact[n];return null}
  nonempty++;
  const req=pairs.map(([a,b],i)=>({a,b,bits:1n<<BigInt(i),alt:new Map()})).filter(r=>required&r.bits);
  const lookup=new Map(req.map(r=>[pairIndex[r.a][r.b],r]));
  for(let a of enabled)for(let i=0;i<a.cl.length;i++)for(let j=i+1;j<a.cl.length;j++){
   let r=lookup.get(pairIndex[a.cl[i]][a.cl[j]]);if(!r)continue;
   let anchors=((1<<n)-1)^dupMask;anchors|=(1<<r.a)|(1<<r.b);
   let masks=a.p.map((v,k)=>(anchors>>k&1)?v:0);r.alt.set(masks.join(","),masks)
  }
  let alternatives=req.map(r=>{let arr=[...r.alt.values()];return arr.filter((a,i)=>!arr.some((b,j)=>i!==j&&b.every((v,k)=>(a[k]&v)===v)&&b.some((v,k)=>v!==a[k])))});
  if(alternatives.some(a=>!a.length))throw Error("coverage inconsistent");
  let path=[],sol=null; const cat=(i,j)=>i!==j&&(floor&bit(i,j))?-2:dot(i,j);
  let stronger=enabled.filter(a=>{let o=a.o||[];if(!o.length)return true;for(let i=0;i<o.length;i++)for(let j=i+1;j<o.length;j++)for(let k=j+1;k<o.length;k++){let x=cat(o[i],o[j]),y=cat(o[j],o[k]),z=cat(o[i],o[k]);if(x>-2&&y>-2&&z===0&&(x===0||y===0))return false}return true});

  function strengthen(){const before=Array(n).fill(0);let seen=0;for(let k of path){before[k]=seen;seen|=1<<k}
    let mandatory=new Set();
    for(let r of req){let opts=[];for(let a of stronger)if((a.pairMask&r.bits)!==0n){
      let anchors=(((1<<n)-1)^dupMask)|(1<<r.a)|(1<<r.b);
      if(a.p.every((v,k)=>!(anchors>>k&1)||(v&before[k])===v)){
         let tri=new Set(),o=a.o;for(let i=0;i<o.length;i++)for(let j=i+1;j<o.length;j++)for(let k=j+1;k<o.length;k++)tri.add([Math.min(o[i],o[k]),o[j],Math.max(o[i],o[k])].join(","));
         opts.push(tri);
      }
    }
    // If the stronger exact ordered triangle rule leaves an empty requirement,
    // the candidate class order was already impossible. Otherwise only common
    // triangle equalities are mandatory.
    if(!opts.length)return null;for(let e of opts[0])if(opts.every(s=>s.has(e)))mandatory.add(e)
    }return mandatory
  }
  function verifyOrder(path,mandatory){
    if(mandatory===null)return;
    if(checked===null){let certs=certMap.get(pkey);assert(certs,"missing floor panel certificate "+pkey);usedPanels.add(pkey);checked=certs.map(c=>validateCertificate(c,cat))}
    const k=checked.findIndex(tri=>tri.every(e=>mandatory.has(e)));assert(k>=0,"no exact reusable Farkas certificate "+pkey+" order "+path.join(","));usedCerts.add(pkey+"#"+k)
  }

  function dfs(used,alive){nodes++;if(used===(1<<n)-1){certified++;verifyOrder(path,strengthen());return}
   for(let k=0;k<n;k++)if(!(used>>k&1)){let next=[],ok=true;for(let ar of alive){let v=ar.filter(a=>(a[k]&used)===a[k]);if(!v.length){ok=false;break}next.push(v)}if(ok){path.push(k);dfs(used|1<<k,next);path.pop()}else{dead++;covered+=fact[n-path.length-1]}}return false}
  dfs(0,alternatives);return null
 }
 for(let code=codeOnly;code<=codeOnly;code++){let c=code,f=0n,edges=[];for(let e of eligible){let z=c%3;c=Math.floor(c/3);if(z){let [a,b]=e[z-1];f|=bit(a,b);edges.push([a,b])}}floorPanels++;let sol=solve(f);if(sol){pass++;if(!sample)sample={edges,sol}}}
 assert(covered+certified===fact[n],"exact representative order coverage "+pkey);return {nodes,dead,covered,certified,empty}
}
let reps=0,orbitPanels=0,totalNodes=0,totalDead=0,totalCovered=0,totalCertified=0,initialEmpty=0;
for(let rep of canonical.values())if(rep.edges.length){
 const r=analyze(rep.S,rep.code,rep);
 reps++;orbitPanels+=rep.orbit;totalNodes+=r.nodes;totalDead+=r.dead;totalCovered+=r.covered;totalCertified+=r.certified;initialEmpty+=r.empty;
}
assert(orbitPanels===66240&&totalCovered+totalCertified===reps*fact[n],"all nonempty floor panels");
assert(usedPanels.size===45&&totalCertified===4890,"all rational certificate order coverage");
assert(usedCerts.size===223,"all exact sparse certificates used");
console.log(JSON.stringify({physicalPanels,canonical:canonical.size,floorRepresentatives:reps,orbitPanels,initialEmpty,totalNodes,totalDead,totalCovered,totalCertified,certPanels:usedPanels.size,certs:usedCerts.size,checkedEqTerms,checkedUbTerms,survivors:0}));
