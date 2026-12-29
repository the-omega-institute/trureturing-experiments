const assert=b=>{if(!b)throw Error('assert')};
let words=0,survive=0,maxS=0,gramsets=0,rotations=0;
for(let m=1;m<=12;m++)for(let a=0;a<m+2;a++)for(let b=a+1;b<m+2;b++){
 for(let flip=0;flip<2;flip++){let seq=Array(m+2).fill('s');seq[a]=flip?'b':'a';seq[b]=flip?'a':'b';let p=seq.flatMap((c,i)=>c==='s'?[i]:[]);words++;
 if(p.slice(1).every((v,i)=>seq.slice(p[i]+1,v).includes('a')&&seq.slice(p[i]+1,v).includes('b'))){assert(m<=2);survive++;maxS=Math.max(maxS,m);}
 }}
const dirs=[[1n,0n],[0n,1n],[-1n,0n],[0n,-1n]];
for(const q of [[3n,4n],[5n,12n],[8n,15n]])for(let sw of [false,true])for(let a of [-1n,1n])for(let b of [-1n,1n])dirs.push([a*q[sw?1:0],b*q[sw?0:1]]);
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1],det=(a,b)=>a[0]*b[1]-a[1]*b[0];
function visit(S,i){if(S.length){gramsets++;let lo=S.find(a=>S.every(b=>dot(a,b)>=0n&&det(a,b)>=0n));assert(lo);let rs=S.map(x=>[dot(lo,x),det(lo,x)]);assert(rs.every(x=>x[0]>=0n&&x[1]>=0n));for(let j=0;j<S.length;j++)for(let k=0;k<S.length;k++){assert(dot(rs[j],rs[k])===dot(lo,lo)*dot(S[j],S[k]));rotations++;}}
if(S.length===5)return;for(let j=i;j<dirs.length;j++)if(S.every(x=>dot(x,dirs[j])>=0n))visit([...S,dirs[j]],j+1);}
visit([],0);
console.log(JSON.stringify({words,survive,maxS,gramsets,rotations}));
