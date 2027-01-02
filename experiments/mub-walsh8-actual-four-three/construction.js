// Literal real 512-dimensional Walsh-monomial (4,3)-UM.
// A[s,b] is a signed integer 512 x 64 isometry before normalization.
// For s=0 its column norm squared is 1; for s=1,2,3 it is 8.
const ck=(x,msg)=>{if(!x)throw Error(msg||"assert")};
const f=[0,1,3,6,7,4,5,2],n=8,r=64,D=512;
const parity=x=>{let y=0;while(x){x&=x-1;y^=1}return y};
const dot=(x,y)=>parity(x&y),sg=x=>x&1?-1:1;
for(let a=0;a<8;a++)for(let b=0;b<8;b++)if(a!==b)ck(dot(f[a]^f[b],a^b)===1,"octonionic sign rule");
const ell=[1,8,8,8];
function rows(s,b){
 const out=Array(D).fill(null);
 for(let g=0;g<8;g++)for(let x=0;x<8;x++)for(let a=0;a<8;a++){
  if(s===0&&a!==b)continue;
  let gg=g,xx=x,sign=s===0?0:dot(a,b);
  if(s===2){gg=g^a;sign^=dot(f[a],g);}
  if(s===3){xx=x^a;sign^=dot(f[a],x)^dot(g,f[x]^f[xx]);}
  let j=(a*8+gg)*8+xx;ck(out[j]===null,"signed column support collision");
  out[j]=[g*8+x,sg(sign)];
 }
 return out;
}
const A=Array.from({length:4},(_,s)=>Array.from({length:8},(_,b)=>rows(s,b)));
const zero=()=>Array.from({length:r},()=>new Map());
function overlap(A,B){const M=zero();for(let k=0;k<D;k++)if(A[k]&&B[k]){
 const [i,u]=A[k],[j,v]=B[k],w=(M[i].get(j)||0)+u*v;
 if(w)M[i].set(j,w);else M[i].delete(j);
}return M;}
function trans(A){let B=zero();for(let i=0;i<r;i++)for(let [j,v]of A[i])B[j].set(i,v);return B;}
function mul(A,B){let C=zero();for(let i=0;i<r;i++)for(let [k,a]of A[i])for(let[j,b]of B[k]){
 let v=(C[i].get(j)||0)+a*b;if(v)C[i].set(j,v);else C[i].delete(j);
}return C;}
function scalar(A,c){for(let i=0;i<r;i++){ck(A[i].size===(c===0?0:1),"scalar support");ck((A[i].get(i)||0)===c,"scalar value");}}
function symScalar(A,c){let B=trans(A);for(let i=0;i<r;i++){
 let js=new Set([...A[i].keys(),...B[i].keys(),i]);
 for(let j of js)ck((A[i].get(j)||0)+(B[i].get(j)||0)===(i===j?c:0),"triple anticommutator");
}}
const M=Array.from({length:4},()=>Array.from({length:8},()=>Array.from({length:4},()=>Array(8))));
let own=0,pairs=0,triples=0;
for(let s=0;s<4;s++)for(let a=0;a<8;a++)for(let t=0;t<4;t++)for(let b=0;b<8;b++){
 let X=overlap(A[s][a],A[t][b]);M[s][a][t][b]=X;
 if(s===t){scalar(X,a===b?ell[s]:0);own++;}
 else{scalar(mul(X,trans(X)),ell[s]*ell[t]/8);pairs++;}
}
for(let s=0;s<4;s++)for(let t=0;t<4;t++)if(t!==s)for(let u=t+1;u<4;u++)if(u!==s)
for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++){
 let X=mul(mul(M[s][a][t][b],M[t][b][u][c]),M[u][c][s][a]);
 symScalar(X,2*ell[s]*ell[t]*ell[u]/64);triples++;
}
ck(own===256&&pairs===768&&triples===6144,"coverage");
// A selected fourth-order compression fails, hence no 4-UM assertion.
// For each permutation of the other settings, take unnormalized cyclic product.
let fourth=zero();let perm=[[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];
for(let p of perm){let [s,t,u]=p,X=mul(mul(mul(M[0][0][s][0],M[s][0][t][0]),M[t][0][u][0]),M[u][0][0][0]);
 for(let i=0;i<r;i++)for(let[j,v]of X[i]){let w=(fourth[i].get(j)||0)+v;if(w)fourth[i].set(j,w);else fourth[i].delete(j);}
}
// Required unnormalized scalar is 6*ell0*ell1*ell2*ell3/8^3 = 6.
let bad=[];for(let i=0;i<r;i++){let js=new Set([...fourth[i].keys(),i]);for(let j of js)if((fourth[i].get(j)||0)!==(i===j?6:0))bad.push([i,j,fourth[i].get(j)||0,i===j?6:0]);}
ck(bad.length>0,"fourfold countercheck");
console.log("PASS literal dimension",D,"rank",r,"own",own,"ordered pairs",pairs,"anchored triple cycles",triples,"non-fourfold first defect",bad[0],"defect entries",bad.length);
