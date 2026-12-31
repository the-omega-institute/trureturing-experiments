// Literal projective-product, voltage-cover, and retained-edge selection replay.
const result = (() => {

const mod=(x,p)=>((x%p)+p)%p;const inv=(x,p)=>{for(let i=1;i<p;i++)if(mod(x*i,p)===1)return i;throw Error("not inv")};
const act=(x,p,b,k)=>{let a=[[[1,0],[0,1]],[[b-1,b+1],[b,0]],[[1,0],[1,1]],[[1,-b],[0,1]]][k];let u=x===p?1:x,v=x===p?0:1;let q=mod(u*a[0][0]+v*a[1][0],p),r=mod(u*a[0][1]+v*a[1][1],p);return r?mod(q*inv(r,p),p):p};
const fp=[[0,0,"0321"],[1,2,"1230"],[2,1,"2310"],[3,3,"1023"]];
const records=[];for(let k=0;k<4;k++)for(let x=0;x<=13;x++)for(let y=0;y<=31;y++){let t=32*x+y,u=448+32*act(x,13,9,k)+act(y,31,25,k);records.push([t,fp[k][0],u,fp[k][1],fp[k][2].split("").map(Number)])}
const word="GGXYZTISMF@EICJADUKOEPOWPJEYKSTWFAHFBAARDPILCZBKXJNJX@B@OV@S"+"AK@PPGIAOEPW@JUS@TDFQPU@DVZYZCWKHKKRWAUCVYYCHKOSRGCYDCVHOZRE"+"RYJPUUTWFLPRAMHXRPXMEUW@RZFH@DTUUBVFNGFQOWLBFOJWFNTVXGZWDIHT"+"KVWDLORHEUAZTDQEEGAFPNSBQDYKJVNLZEMYEMHXOSCMPAKDQRJICTINKGAU"+"DSCQHASFJHXTZSAYLZMXFJIGOFKC@@ASWCXM@I@WWMFQQCZFQ@VALW@C@@I";
if(word.length!==299)throw Error("voltage transcription");
let z=Array(1792).fill(0);for(let i=0;i<299;i++)for(let j=0;j<3;j++)z[3*i+j]=Math.floor((word.charCodeAt(i)-64)/3**j)%3;
const lifted=[];for(let j=0;j<records.length;j++){let [t,f,u,g,p]=records[j];for(let i=0;i<3;i++)lifted.push([3*t+i,f,3*u+(i+z[j])%3,g,p])}
const edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const slot=(a,b)=>edges.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
function roots(N,rec){let a=Array.from({length:6*N},(_,i)=>i);function root(i){while(a[i]!==i){a[i]=a[a[i]];i=a[i]}return i}function un(i,j){let p=root(i),q=root(j);if(p!==q)a[Math.max(p,q)]=Math.min(p,q)}
let face=new Set();for(let [t,f,u,g,p] of rec){if(face.has(4*t+f)||face.has(4*u+g)||p[f]!==g)throw Error("face data");face.add(4*t+f);face.add(4*u+g);for(let i=0;i<6;i++){let [x,y]=edges[i];if(x!==f&&y!==f)un(6*t+i,6*u+slot(p[x],p[y]))}}if(face.size!==4*N)throw Error("face slots");
let r=a.map((_,i)=>root(i)),m=new Map();for(let i=0;i<r.length;i++){if(!m.has(r[i]))m.set(r[i],[]);m.get(r[i]).push(i)}let ms=[...m.values()].sort((a,b)=>a[0]-b[0]),lab=new Map(ms.map((p,i)=>[p[0],i]));return {ms,r:r.map(x=>lab.get(x))}}
const Q=roots(896,records),T=roots(2688,lifted);if(Q.ms.length!==896||Q.ms.some(x=>x.length!==6)||T.ms.length!==2420)throw Error("edge counts");
let hist={};for(let x of T.ms)hist[x.length]=(hist[x.length]||0)+1;if(hist[6]!==2286||hist[18]!==134)throw Error("degrees");
let eligible=T.ms.map((x,i)=>new Set(x.map(a=>Math.floor(a/6))).size===x.length?i:-1).filter(x=>x>=0);
let G=T.ms.map(()=>new Set());for(let t=0;t<2688;t++){let g=T.r.slice(6*t,6*t+6);for(let u of g)for(let v of g)if(u!==v)G[u].add(v)}
let rem=new Set(eligible),sel=[];while(rem.size){let best=-1,d=1e9;for(let i of rem){let k=[...G[i]].filter(x=>rem.has(x)).length;if(k<d){d=k;best=i}}sel.push(best);rem.delete(best);for(let j of G[best])rem.delete(j)}
let ss=new Set(sel),ct=0,v6=0,v18=0;for(let t=0;t<2688;t++){let n=T.r.slice(6*t,6*t+6).filter(i=>ss.has(i)).length;if(n>1)throw Error("non independent");ct+=n}
for(let i of sel){if(T.ms[i].length===6)v6++;else if(T.ms[i].length===18)v18++;else throw Error("bad valence")}
if(ct!==6*v6+18*v18)throw Error("literal count");
return {eligible:eligible.length,kept:sel.length,v6,v18,ct,hist,sel};

})();
if(result.kept!==348 || result.eligible!==2418 || result.ct!==2088 || result.v6!==348 || result.v18!==0) throw Error('certificate count');
console.log(JSON.stringify(result));
