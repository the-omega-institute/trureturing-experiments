// CFMP literal 160-cell mixed-target cut exclusion, exact integer JS replay.
// Protected source: D5/S3/Geometry/Hyperideal/CFMPConnectedMixedCapObstruction.lean blob 131f1d035e49f42c714f49a240193784d2c10c29.
// Arrays were read literally from protected source. Face indices are omitted vertex colors; local edge is specified by the complementary pair of face colors.
const p=[[0,1,2,3,4,41,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,5,68,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67,42,69,70,71,72,73,74,75,76,77,78,79],[1,2,0,15,38,35,20,13,12,16,30,24,21,5,25,29,10,18,3,26,37,23,32,17,6,36,27,22,11,14,4,19,8,9,28,33,39,7,31,34,41,42,40,55,78,75,60,53,52,56,70,64,61,45,65,69,50,58,43,66,77,63,72,57,46,76,67,62,51,54,44,59,48,49,68,73,79,47,71,74],[30,10,4,7,19,3,26,38,24,37,14,39,17,25,16,18,0,5,8,34,2,27,6,28,35,12,33,29,32,20,31,36,9,21,23,15,22,13,11,1,70,50,44,47,59,43,66,78,64,77,54,79,57,65,56,58,40,45,48,74,42,67,46,68,75,52,73,69,72,60,71,76,49,61,63,55,62,53,51,41],[3,29,37,4,0,26,30,34,11,1,7,17,16,9,33,13,14,38,12,6,8,24,20,15,19,18,32,39,23,5,2,28,10,36,21,27,25,22,35,31,43,69,77,44,40,66,70,74,51,41,47,57,56,49,73,53,54,78,52,62,48,64,60,55,59,58,72,79,63,45,42,68,50,76,61,67,65,46,75,71]], ip=[[0,1,2,3,4,41,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,5,68,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67,42,69,70,71,72,73,74,75,76,77,78,79],[2,0,1,18,30,13,24,37,32,33,16,28,8,7,29,3,9,23,17,31,6,12,27,21,11,14,19,26,34,15,10,38,22,35,39,5,25,20,4,36,42,40,41,58,70,53,64,77,72,73,56,68,48,47,69,43,49,63,57,71,46,52,67,61,51,54,59,66,74,55,50,78,62,75,79,45,65,60,44,76],[16,39,20,5,2,17,22,3,18,32,1,38,25,37,10,35,14,12,15,4,29,33,36,34,8,13,6,21,23,27,0,30,28,26,19,24,31,9,7,11,56,79,60,45,42,57,62,43,58,72,41,78,65,77,50,75,54,52,55,44,69,73,76,74,48,53,46,61,63,67,40,70,68,66,59,64,71,49,47,51],[4,9,30,0,3,29,19,10,20,13,32,8,18,15,16,23,12,11,25,24,22,34,37,28,21,36,5,35,31,1,6,39,26,14,7,38,33,2,17,27,44,49,70,40,43,69,77,50,60,53,72,48,58,55,56,63,52,51,65,64,62,74,59,68,61,76,45,75,71,41,46,79,66,54,47,78,73,42,57,67]], rows=[[0,1,[0,1,2]],[0,1,[3,15,29,14,25,36,39,34,28,11,24,6,20,37,7,13,41,68,51,64,46,60,77,47,53,45,75,73,49,56,50,70,44,78,71,59,66,67,62,72,48,52,61,63,57,58,43,55,69,54,65,76,79,74,42,40,5,35,33,9,16,10,30,4,38,31,19,26,27,22,32,8,12,21,23,17,18]],[0,2,[0,30,31,36,22,6,26,33,21,27,29,20,2,4,19,34,23,28,32,9,37,13,25,12,17,41,50,54,56,40,70,71,76,62,46,66,73,61,67,69,60,68,72,49,77,53,65,52,57,45,43,47,78,51,79,5,3,7,38,11,39,1,10,14,16]],[0,2,[8,24,35,15,18]],[0,2,[42,44,59,74,63]],[0,2,[48,64,75,55,58]],[0,3,[0,3,4]],[0,3,[1,29,41,69,45,66,72,50,47,74,61,64,59,62,60,48,51,57,78,75,67,79,71,42,77,46,70,68,63,55,53,49,5,26,32,10,7,34,21,24,19,6,30,2,37,22,20,8,11,17,38,35,27,39,31,28,23,15,13,9]],[0,3,[12,16,14,33,36,25,18]],[0,3,[40,43,44]],[0,3,[52,56,54,73,76,65,58]],[1,2,[0,10,29,6,19,39]],[1,2,[1,16,2,30,38,28,22,24,5,18,32,33,12,23,34,21,26,35,3,37,7,4,31,25,8,11,36,27,15,17,13,14,9,20]],[1,2,[40,50,69,46,59,79]],[1,2,[41,56,42,70,78,68,62,64,45,58,72,73,52,63,74,61,66,75,43,77,47,44,71,65,48,51,76,67,55,57,53,54,49,60]],[1,3,[0,18,8,28,21,11,23,3,30,1,15,7,39,38,5,19,24,31,34,12,9]],[1,3,[2,20,32,16,29,13,33,25,17,4]],[1,3,[6,10,37,27,36,14,35,26,22]],[1,3,[40,58,48,68,61,51,63,43,70,41,55,47,79,78,45,59,67,76,54,75,66,62,46,50,77,64,71,74,52,49]],[1,3,[42,60,72,56,69,53,73,65,57,44]],[2,3,[0,5,6]],[2,3,[1,27,11,12,14,26,28,34,33,31,23,35,21,8,38,24,4,16,10,3,2,9,39,30,20,18,25,15,37,36,13,32]],[2,3,[7,19,22,29,17]],[2,3,[40,45,46]],[2,3,[41,67,51,52,54,66,68,74,73,71,63,75,61,48,78,64,44,56,50,43,42,49,79,70,60,58,65,55,77,62,69,57,47,59,76,53,72]]];
const A=(b,msg)=>{if(!b)throw Error(msg||"assertion")};
const N=160, P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], W=[[0,5],[1,4],[2,3]];
const face=(f,t)=>t<80?80+p[f][t]:ip[f][t-80];
const degree=rows.map(r=>2*r[2].length),owner=Array.from({length:N},()=>Array(6).fill(-1)),occ=Array.from({length:25},()=>[]);
A(rows.length===25 && degree.every(d=>d>=6) && degree.reduce((a,b)=>a+b,0)===960);
for(let f=0;f<4;f++)for(let a=0;a<80;a++)A(ip[f][p[f][a]]===a&&p[f][ip[f][a]]===a);
for(let j=0;j<6;j++){let [a,b]=P[j],all=[];for(let e=0;e<25;e++){let [c,d,L]=rows[e];if(c!==a||d!==b)continue;A(L.length>0);for(let i=0;i<L.length;i++){let l=L[i];A(ip[a][p[b][l]]===L[(i+1)%L.length]);A(owner[l][j]===-1&&owner[80+p[a][l]][j]===-1);owner[l][j]=e;owner[80+p[a][l]][j]=e;all.push(l)}}A(all.length===80&&new Set(all).size===80&&all.every(x=>0<=x&&x<80));}
const adj=Array.from({length:N},()=>Array(4)),eid=Array.from({length:N},()=>Array(4));
let faceAudit=0;
for(let t=0;t<N;t++){A(new Set(owner[t]).size===6&&owner[t].every(e=>e>=0));for(let f=0;f<4;f++){let u=face(f,t);A(u!==t&&face(f,u)===t);adj[t][f]=u;eid[t][f]=4*(t<80?t:u)+f;for(let j=0;j<6;j++)if(P[j].includes(f)){A(owner[t][j]===owner[u][j]);faceAudit++}}}
A(faceAudit===1920);
for(let t=0;t<N;t++)for(let j=0;j<6;j++){let [a,b]=P[j];occ[owner[t][j]].push([t,j,eid[t][a],eid[t][b]])}
A(occ.every((v,e)=>v.length===degree[e]));

const D=8;
const pconst=k=>new Map([[0,BigInt(k)]]);
const pvar=(cap,j)=>new Map([[0,BigInt(D)],[3**j,BigInt(cap-D)]]);
function add(...ps){let r=new Map();for(let p of ps)for(let [i,k] of p)r.set(i,(r.get(i)||0n)+k);return r}
function scale(p,k){return new Map([...p].map(([i,v])=>[i,v*BigInt(k)]))}
function mul(p,q){let r=new Map();for(let [i,a] of p)for(let [j,b] of q){let ii=i+j;for(let k=0;k<4;k++)A(Math.floor(i/3**k)%3+Math.floor(j/3**k)%3<=2);r.set(ii,(r.get(ii)||0n)+a*b)}return r}
function poly(r,Y,Z,V,W){let y=pvar(Y,0),z=pvar(Z,1),v=pvar(V,2),w=pvar(W,3);
 let N=add(scale(add(mul(y,z),mul(v,w)),D),scale(add(mul(y,v),mul(z,w)),r),pconst(-(r*r-D*D)*D));
 let L=add(scale(mul(y,w),2*r),scale(add(pconst(r*r-D*D),mul(y,y),mul(w,w)),D));
 let R=add(scale(mul(z,v),2*r),scale(add(pconst(r*r-D*D),mul(z,z),mul(v,v)),D));
 return [mul(N,N),mul(L,R)]
}
function bernoulli(p){let m=null;for(let j=0;j<81;j++){let sum=0n;for(let [i,c] of p){let k=1;for(let d=0;d<4;d++){let a=Math.floor(i/3**d)%3,b=Math.floor(j/3**d)%3;if(a>b){k=0;break;}k*=a===1?b:2;}sum+=BigInt(k)*c;}if(m===null||sum<m)m=sum;}return m;}
function endpoint(r,y,z,o,v,w){let N=D*(y*z+v*w)+r*(y*v+z*w)-(r*r-D*D)*o,L=2*r*y*w+D*(r*r+y*y+w*w-D*D),R=2*r*z*v+D*(r*r+z*z+v*v-D*D);return N/Math.sqrt(L*R)}

const cert=[[[36,16,16,8,16,16],393,116],[[16,16,16,8,16,16],779,67],[[16,36,16,8,16,16],904,44],[[16,16,36,8,16,16],904,44],[[16,16,16,8,36,16],904,44],[[16,16,16,8,16,36],904,44],[[16,16,16,8,17,16],785,66],[[17,16,16,8,16,16],755,71],[[16,16,17,8,16,16],785,66],[[16,16,16,8,16,17],785,66],[[16,16,36,8,17,16],904,44],[[17,16,36,8,16,16],887,47],[[36,16,17,8,16,16],406,115],[[16,16,16,8,17,36],904,44]];
const certMap=new Map();let coefficients=0,taylors=0;
const sc=100n,den=720n*sc**6n;
function cosLB(t){let j=BigInt(t);return den-360n*j*j*sc**4n+30n*j**4n*sc**2n-j**6n}
for(let [pt,k,t] of cert){
 let [r,Y,Z,o,V,W]=pt;A(o===D&&k>=0&&k<1000&&t>0&&t<=160);
 let [N2,LR]=poly(r,Y,Z,V,W);
 A(bernoulli(add(scale(LR,k*k),scale(N2,-1000000)))>=0n);coefficients+=81;
 A(1000n*cosLB(t)>BigInt(k)*den);taylors++;
 A(!certMap.has(pt.join(",")));certMap.set(pt.join(","),t);
}
function pair(a,b){let S=[0,1,2,3].filter(v=>v!==a&&v!==b);return P.findIndex(p=>p[0]===S[0]&&p[1]===S[1])}
const F=P.map(([a,b])=>{let [c,d]=[0,1,2,3].filter(v=>v!==a&&v!==b);return [pair(c,d),pair(c,a),pair(c,b),pair(a,b),pair(d,b),pair(d,a)];});
const critical=degree.map((d,e)=>[d,e]).filter(([d,e])=>d===6).map(x=>x[1]);A(critical.join(",")==="0,6,9,20,23");
let min=Infinity,capTests=0,sumsTests=0,used=new Set(),rowMargins=[];
for(let u of critical) {
 let cap=degree.map((d,e)=>e===u?36:u===9&&e===4?17:16),s=degree.map(()=>0),rowMin=Infinity;
 for(let t=0;t<N;t++)for(let [i,j] of W){A((cap[owner[t][i]]-D)*(cap[owner[t][j]]-D)<4*D*D);capTests++;}
 for(let t=0;t<N;t++)for(let q=0;q<6;q++){
  let x=F[q].map(j=>cap[owner[t][j]]);x[3]=D;let key=x.join(","),lo=certMap.get(key);A(lo!==undefined);used.add(key);s[owner[t][q]]+=lo;
 }
 for(let e=0;e<25;e++){let margin=s[e]*7-((degree[e]>=10||e===u)?4400:2200);A(margin>0);min=Math.min(min,margin);rowMin=Math.min(rowMin,margin);sumsTests++;}
 rowMargins.push([u,rowMin]);
}
A(capTests===2400&&sumsTests===125&&used.size===cert.length&&coefficients===81*cert.length&&taylors===cert.length);
const outcome={patterns:cert.length,coefficients,taylors,capTests,sumsTests,minMargin:min,rowMargins};
typeof text==="function"?text(outcome):console.log(JSON.stringify(outcome,null,2));
