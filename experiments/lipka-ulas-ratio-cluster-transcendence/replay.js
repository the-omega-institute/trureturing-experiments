const mul=(A,B)=>[A[0]*B[0]+A[1]*B[2],A[0]*B[1]+A[1]*B[3],A[2]*B[0]+A[3]*B[2],A[2]*B[1]+A[3]*B[3]];
const eq=(A,B)=>A.every((x,i)=>x===B[i]);const ck=(x)=>{if(!x)throw Error("failed")};
const I=[1n,0n,0n,1n],F0=[0n,1n,1n,1n],F1=[2n,1n,1n,1n],A=(d)=>[BigInt(d),1n,1n,0n];
const prod=(xs)=>xs.reduce(mul,I);const code=(g)=>g===2?[3]:[2,1,2];const phi=(g)=>prod([F1,...Array(g-1).fill(F0)]);
for(const g of [2,4])ck(eq(mul(phi(g),A(1)),prod([A(1),...code(g).map(A)])));
function e(j){ck(j>0);let a=0;while(j%2===0){a^=1;j/=2}return a}
let panels=0,gaps=0,digits=0,complexity=0,aperiodicity=0;
for(let start=130;start<512;start++){let ix=[];for(let v=0;v<110;v++)if(e(start-v))ix.push(v);let gs=ix.slice(1).map((x,i)=>x-ix[i]);ck(gs.every(g=>g===2||g===4));const ds=gs.flatMap(code);ck(eq(mul(prod(gs.map(phi)),A(1)),prod([A(1),...ds.map(A)])));let out=[];for(let i=0;i<ds.length;){if(ds[i]===3){out.push(2);i++}else{ck(ds.slice(i,i+3).join("")==="212");out.push(4);i+=3}}ck(gs.join()===out.join());panels++;gaps+=gs.length;digits+=ds.length}
for(let n=1;n<=100;n++){const M=2**Math.ceil(Math.log2(n+1));let words=new Set();for(let c=0;c<M;c++)for(let bit=0;bit<=1;bit++){let w="";for(let v=0;v<n;v++){let j=(c-v+M)%M;w+=j?e(j):bit}words.add(w)}ck(words.size<=4*(n+1));complexity+=words.size}
for(let c=0;c<32;c++)for(let L=1;L<=32;L++){let a=0,k=L;while(k%2===0){k/=2;a++}let b=a+1;let mod=2**(b+1);let v=((c-2**b)%mod+mod)%mod+100*mod;ck(e(v-c)!==e(v+L-c));aperiodicity++}
console.log("PASS",panels,"actual past panels",gaps,"gaps",digits,"ordinary digits",complexity,"finite suffix complexity controls",aperiodicity,"phase-period contradictions")
