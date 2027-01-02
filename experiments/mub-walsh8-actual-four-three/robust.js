// Exact joint-adjoint-signature obstruction, Walsh label set F_2^3.
// No field approximations, no Pauli representation assumption.
const ck=x=>{if(!x)throw Error("certificate")};
const parity=x=>{let r=0;while(x){x&=x-1;r^=1}return r};
const pairs=[];for(let i=1;i<=7;i++)for(let j=i+1;j<=7;j++)pairs.push([i,j]);
const U=[0,1,2,4,8,16,32,63],W=U.map(x=>x<<6);
let eligible=0,pass=0,failed=0,hist={},masks={};
for(let n=0;n<(1<<21);n++){
 const R=Array(8).fill(0);
 for(let i=1;i<=7;i++)R[i]=1<<i;
 for(let k=0;k<21;k++){const [i,j]=pairs[k];if(n>>k&1)R[i]|=1<<j;else R[j]|=1<<i;}
 if(R.some(parity))continue;
 eligible++;
 // Joint conjugation signature Gram, generators U_1..U_6,W_1..W_6.
 const G=Array(12).fill(0);
 for(let i=0;i<6;i++)for(let j=0;j<6;j++){
  if(i!==j){G[i]|=1<<j;G[i+6]|=1<<(j+6);}
  if(R[i+1]>>(j+1)&1){G[i]|=1<<(j+6);G[j+6]|=1<<i;}
 }
 const sig=x=>{let r=0;for(let i=0;i<12;i++)r|=parity(x&G[i])<<i;return r};
 const sgU=U.map(sig),sgW=W.map(sig);
 // Check compression to six generator signatures still recovers full C.
 for(let i=1;i<=7;i++)for(let j=1;j<=7;j++)ck(parity(U[i]&sgW[j])===(R[i]>>j&1));
 let good=true;
 for(let d=1;d<=7&&good;d++)for(let y=1;y<=7&&good;y++)if(y!==d){
  const cnt=new Map();
  for(let t=0;t<8;t++){
   const uf=U[t]^U[t^y],ws=sgW[t]^sgW[t^d];
   if(parity(uf&ws)===0){
    const s=sgU[t]^sgU[t^y]^ws;
    cnt.set(s,(cnt.get(s)||0)+1);
   }
  }
  if([...cnt.values()].some(x=>x===1)){
   good=false;failed++;hist[d+","+y]=(hist[d+","+y]||0)+1;let best=13;for(let [x,c] of cnt)if(c===1){let D=[...cnt.keys()].filter(y=>y!==x).map(y=>y^x);for(let i=0;i<12;i++){if(D.every(z=>z&(1<<i))&&best>1)best=1;for(let j=i+1;j<12;j++){let M=(1<<i)|(1<<j);if(D.every(z=>z&M)&&best>2)best=2;for(let k=j+1;k<12;k++){let N=M|(1<<k);if(D.every(z=>z&N)&&best>3)best=3;}}}}ck(best<=3);masks[best]=(masks[best]||0)+1;
  }
 }
 if(good)pass++;
}
ck(eligible===32768&&failed===32768&&pass===0);
console.log("PASS",eligible,"all even-parity cross-sign patterns,",failed,"singleton obstructions",JSON.stringify(hist),JSON.stringify(masks));
