// Exact finite-character and arithmetic controls for split primary over uniformizer tower.
const A=(v,m)=>{if(!v)throw Error(m)},P=(p,n)=>p**BigInt(n);
function vp(x,p,c){if(x===0n)return c+1;let v=0;while(v<=c&&x%p===0n){x/=p;v++}return v}
function f(p,n,b,c){let u=Math.min(vp(b,p,n),vp(c,p,n)+1);if(u===0||(u<n&&vp(b-p*c,p,n)>u))return(p+1n)*P(p,n-u-1);if((u>=1&&u<n)||(u===n&&u===vp(c,p,n)+1))return 2n*P(p,n-u);return 0n}
let panels=0,actions=0,projections=0,rows=0,diffs=0,characterSum=0;
function psi(p,U,x){let s=0n,l=0n;for(let i=0;i<U.length;i++){let r=U[i]<x?U[i]:x;if(r>l)s+=(r-l)*P(p,i);l=U[i];if(r===x)return s}throw Error("break beyond pure uniformizer")}
for(const p0 of [3,5,7,11,13,17,19])for(let n=1;n<=9;n++)for(let m=0;m<=n;m++){
 const p=BigInt(p0),M=P(p,n),G=P(p,m);
 const U=Array.from({length:n},(_,i)=>i===n-1?(p+1n)*P(p,n-1)-1n:2n*P(p,i+1)-1n);
 const T=Array.from({length:m},(_,i)=>i===0?1n:(p+1n)*P(p,i-1)-1n);
 let total=0n,uniform=0n;
 for(let j=1;j<=n;j++)uniform+=(P(p,j)-P(p,j-1))*(U[j-1]+1n);
 for(let j=1;j<=m;j++){
    const v=psi(p,U,T[j-1]);
    const expect=j===1?1n:1n+2n*(P(p,2*j-4)-1n)/(p+1n)+(p-1n)*P(p,2*j-4);
    A(v===expect,"split Herbrand");rows++;
    if(j>1){const inert=1n+2n*(P(p,2*j-2)-1n)/(p+1n);A(inert-v===(p-1n)*P(p,2*j-4),"inert/split gap");diffs++}
    total+=(P(p,j)-P(p,j-1))*(v+1n);
 }
 if(m>0){
   let q=P(p,3*m-3)-1n;A(q%(p*p+p+1n)===0n,"cubic series denominator");
   let c=p*(p*p+1n)*q/(p*p+p+1n)+2n*p*p*(P(p,m-1)-1n);
   A(c%(p+1n)===0n && total===2n*(p-1n)+c/(p+1n),"closed different");
 }else A(total===0n,"trivial");
 // Independent full local ray cardinal via actual Coleman threshold; sum exact conductor masses.
 let last=1n,direct=0n;
 for(let i=1;i<=n;i++){
   const A_i=2n*P(p,i-1),B_i=(p+1n)*P(p,i-1);
   const cA=P(p,i-1+Math.min(m,i));
   const cB=i===n?M*G:P(p,i-1+Math.min(m,i+1));
   direct+=A_i*(cA-last)+B_i*(cB-cA);last=cB;
 }
 A(direct===G*uniform+total,"full character count / transitivity");characterSum++;
 if(M*G<=250000n){
   for(const w of [1n,2n]){
     const c1=P(p,n-m)*w;
     let direct2=0n,first=new Map();
     for(let a=0n;a<M;a++)for(let e=0n;e<G;e++){
       const h=f(p,n,a,c1*e);direct2+=h;let old=first.get(e);if(old===undefined||h<old)first.set(e,h);actions++;
     }
     A(direct2===direct,"literal all character sum");
     for(let j=0;j<=m;j++){
       let firstAt=j===0?0n:T[j-1]+1n,count=0n;
       for(const [e,c] of first)if(c<=firstAt)count++;
       A(count===P(p,j),"literal projected count first conductor");projections++;
       if(j>=1){
          let prev=0n;for(const [e,c] of first)if(c<firstAt)prev++;
          A(prev===P(p,j-1),"sharp projected jump");projections++;
       }
     }
   }
 }
 panels++;
}
console.log(JSON.stringify({panels,actions,projections,rows,diffs,characterSum}));
