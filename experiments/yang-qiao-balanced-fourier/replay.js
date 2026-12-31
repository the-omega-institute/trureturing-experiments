// Exact modular Fourier minor rank certificate for Yang–Qiao Eq.49.
const chk=(b,m)=>{if(!b)throw Error(m)};
function verify(d,p,r,a,b){
 const mod=x=>((x%p)+p)%p;
 const pow=(x,e)=>{let q=1;while(e){if(e&1)q=mod(q*x);x=mod(x*x);e>>=1;}return q};
 for(let i=2;i*i<=p;i++)chk(p%i!==0,"prime");
 chk(pow(r,d)===1,"root");
 for(let i=1;i<d;i++)chk(pow(r,i)!==1,"primitive");
 chk(d===8?mod(pow(r,4)+1)===0:mod(pow(r,4)-pow(r,3)+pow(r,2)-r+1)===0,"cyclotomic");
 const W=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>pow(r,i*j)));
 const comb=k=>{let a=[];function f(i,L){if(L.length===k){a.push(L);return}for(let j=i;j<d;j++)f(j+1,[...L,j])}f(0,[]);return a};
 const rank=A=>{
  A=A.map(x=>x.slice());let k=0;
  for(let j=0;j<A[0].length;j++){
   let h=A.findIndex((v,i)=>i>=k&&v[j]!==0);if(h<0)continue;
   [A[k],A[h]]=[A[h],A[k]];
   let u=pow(A[k][j],p-2);A[k]=A[k].map(x=>mod(x*u));
   for(let i=k+1;i<A.length;i++){let v=A[i][j];A[i]=A[i].map((x,t)=>mod(x-v*A[k][t]));}
   k++;
  }return k;
 };
 const is=comb(a),js=comb(b);
 let count=0;
 for(const J of js)for(const I of is){
  const K=Array.from({length:d},(_,i)=>i).filter(i=>!I.includes(i));
  chk(rank(K.map(k=>J.map(j=>W[k][j])))===b,"complementary rank");
  count++;
 }
 const rows=[0,d/2],cols=Array.from({length:d/2},(_,j)=>2*j);
 chk(rows.length*cols.length===d&&rows.length+cols.length===a+b,"unbalanced sizes");
 for(const i of rows)for(const j of cols)chk((i*j)%d===0,"unbalanced phase one");
 return {dimension:d,modulus:p,root:r,balancedSizes:[a,b],complementaryRows:d-a,fullColumnRankChecks:count,rank:b};
}
const result=[verify(8,17,2,3,3),verify(10,31,15,3,4)];
console.log(JSON.stringify(result));