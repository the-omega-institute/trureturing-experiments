const ck=x=>{if(!x)throw Error("assert")},pop=x=>{let c=0;while(x){x&=x-1;c++}return c},T=Array.from({length:128},(_,x)=>x).filter(x=>pop(x)===3),id=new Map(T.map((x,i)=>[x,i])),C=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){let A=[a,b,c],B=Array.from({length:7},(_,i)=>i).filter(i=>!A.includes(i));for(let x of B)for(let y of B)for(let z of B)if(x!==y&&x!==z&&y!==z){let X=[x,y,z],p=0n,q=0n;for(let m=0;m<8;m++){let t=A.reduce((s,i,j)=>s|(1<<(m>>j&1?X[j]:i)),0);if(pop(m)%2)q|=1n<<BigInt(id.get(t));else p|=1n<<BigInt(id.get(t))}if(p>q)[p,q]=[q,p];if(!C.some(([a,b])=>a===p&&b===q))C.push([p,q])}}ck(C.length===105);
// Reorder tests to put cubes containing the selected triple first (only an acceleration).
C.sort((a,b)=>Number((b[0]|b[1])&1n)-Number((a[0]|a[1])&1n));
const cube=C.map(([a,b])=>[Number(a&0xffffffffn)|0,Number(a>>32n),Number(b&0xffffffffn)|0,Number(b>>32n)]);
let stats=[];
for(let k=6;k<=9;k++){let n=0,balanced=0,pair2=0,pair3=0;
 function gen(lo,hi,j,r){if(r===0){n++;for(let i=0;i<cube.length;i++){let [a,b,c,d]=cube[i];if(Boolean((lo&a)|(hi&b))!==Boolean((lo&c)|(hi&d)))return}balanced++;let S=T.filter((x,i)=>i<32?lo&(1<<i):hi&(1<<(i-32)));let dmin=10;for(let u=0;u<7;u++){let F=127^(1<<u);dmin=Math.min(dmin,new Set(S.filter(x=>(x&F)===x).map(x=>Math.min(x,F^x))).size)}if(dmin>=2)pair2++;if(dmin>=3){pair3++;ck(Array.from({length:128},(_,h)=>h).some(h=>pop(h)===4&&Array.from({length:128},(_,p)=>p).some(p=>pop(p)===2&&!(p&h)&&T.every(t=>S.includes(t)===((t&h)===t||t===(127^h)||(p&t)===p))))) }return}for(let i=j;i<=35-r;i++)if(i<32)gen(lo|(1<<i),hi,i+1,r-1);else gen(lo,hi|(1<<(i-32)),i+1,r-1)}
 gen(1,0,1,k-1);stats.push([k,n,balanced,pair2,pair3]);}
ck(JSON.stringify(stats)===JSON.stringify([[6,278256,0,0,0],[7,1344904,0,0,0],[8,5379616,64,0,0],[9,18156204,108,81,27]]));console.log("PASS",C.length,stats);
