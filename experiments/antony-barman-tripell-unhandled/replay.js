// Exact finite certificates for Antony–Barman Theorem 1.9 unhandled cases.
// All arithmetic is BigInt; actual companion and independent sequential recurrence.
const assert=(b,msg)=>{if(!b)throw Error(msg)};
const mod=(x,m)=>(x%m+m)%m;
const I=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]];
const A=b=>[[0n,1n,0n],[0n,0n,1n],[1n,BigInt(b),2n]];
const Ai=b=>[[-BigInt(b),-2n,1n],[1n,0n,0n],[0n,1n,0n]];
function mul(X,Y,m){return X.map(r=>r.map((_,j)=>mod(r.reduce((s,a,k)=>s+a*Y[k][j],0n),m)))}
function pw(b,n,m){let C=n<0n?Ai(b):A(b),R=I; if(n<0n)n=-n;while(n){if(n&1n)R=mul(R,C,m);C=mul(C,C,m);n>>=1n}return R}
function value(b,n,m){let r=pw(b,BigInt(n),m)[0];return mod(r[1]+2n*r[2],m)}
const eq=(X,Y)=>X.every((r,i)=>r.every((a,j)=>a===Y[i][j]));
const scalar=(s)=>I.map(r=>r.map(a=>a*s));
function vp(n,p){if(!n)return Infinity;let v=0;while(n%p===0n){n/=p;v++}return v}
function seq(b,p,L){let v=[],x=0n,y=1n,z=2n;for(let n=0;n<L;n++){v.push(x);[x,y,z]=[y,z,mod(x+BigInt(b)*y+2n*z,p)]}return v}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2}
let report={positive:[],negative:[],matrixOrderPositions:0,positiveValuationChecks:0,lifts:0,rootResidueChecks:0};
const pos=[[1,19,24,7,1,6],[1,151,25,32,108,8],[1,283,94,238,213,159],[1,571,190,461,515,184],[1,877,292,282,239,796],[2,397,66,34,320,271]];
for(let [b,p0,Q0,s0,u0,w0] of pos){
 let p=BigInt(p0),Q=BigInt(Q0),s=BigInt(s0);assert(prime(p0),"prime");assert(eq(pw(b,Q,p),scalar(s)),"projective identity");
 let M=I;for(let k=1;k<Q0;k++){M=mul(M,A(b),p);assert(!eq(M,scalar(M[0][0])),"minimal projective period");report.matrixOrderPositions++}
 let xs=seq(b,p*p,Q0+1);assert(xs.slice(0,Q0).every((x,i)=>(x%p===0n)===(i===0||i===Q0-1)),"zero classes");
 assert(xs[Q0]===p*BigInt(u0)&&xs[Q0-1]===p*BigInt(w0),"anchor slopes");
 assert(value(b,-1,p*p)===0n,"negative anchor");
 let m=p**6n;
 for(let a of [0n,-1n])for(let r=0;r<=4;r++)for(let t0=-30;t0<=30;t0++)if(t0&&BigInt(t0)%p!==0n){let t=BigInt(t0)*p**BigInt(r);assert(vp(value(b,a+Q*t,m),p)===r+1,"all-depth formula sampled");report.positiveValuationChecks++}
 for(let l=1;l<Q0-1;l++)for(let t of [-2n,-1n,0n,1n,2n]){assert(value(b,BigInt(l)+Q*t,p)!==0n,"nonzero residues");report.positiveValuationChecks++}
 report.positive.push({b,p:p0,Q:Q0,s:s0,u:u0,w:w0})
}
const neg=[[1,5,24,3,1,1,4,99,100],[1,29,406,46,25,15,17,null,null],[2,7,57,7,6,6,6,2743,147],[2,83,6806,51,16,66,51,null,null],[1,41,40,-1,0,7,11,null,null]];
for(let [b,p0,N0,l0,u0,d0,center0,ncheck,rescheck] of neg){
 let p=BigInt(p0),N=BigInt(N0),l=BigInt(l0);assert(prime(p0),"prime");assert(eq(pw(b,N,p),I),"matrix period");
 let M=I;for(let k=1;k<N0;k++){M=mul(M,A(b),p);assert(!eq(M,I),"minimal matrix period");report.matrixOrderPositions++}
 let h=p0===41?2:1;
 let m=p**BigInt(h+1),v0=value(b,l,m),v1=value(b,l+N,m),v2=value(b,l+2n*N,m);
 assert(v0===p**BigInt(h)*BigInt(u0),"first value");
 assert(mod(v1-v0,m)===p**BigInt(h)*BigInt(d0),"first difference");
 if(p0===41)assert(mod(v2-2n*v1+v0,m)===20n*p*p,"second difference");
 let roots=[];for(let t=0n;t<p;t++)if(value(b,l+N*t,m)===0n)roots.push(t);
 if(p0===41)assert(String(roots)==="0,29","quadratic roots");else assert(roots.length===1,"simple root");
 let t=roots.at(-1);assert(mod(l+N*t,p)===BigInt(center0),"center");
 if(ncheck!==null){let n=BigInt(ncheck);assert(mod(n-l,N)===0n&&mod(n+1n,p*p)===0n,"negative integer candidate chart");assert(value(b,n,p**3n)===BigInt(rescheck),"excludes integer -1")}
 // Exact Hensel digits, independent integer modular recurrence.
 let centers=[];
 for(let k=1;k<=5;k++){
   let m1=p**BigInt(h+k);assert(value(b,l+N*t,m1)===0n,"lift validity");
   centers.push(String(mod(l+N*t,p**BigInt(k))));
   if(k===5)break;
   let choices=[];for(let u=0n;u<p;u++){let nt=t+u*p**BigInt(k);if(value(b,l+N*nt,m1*p)===0n)choices.push(nt)}
   assert(choices.length===1,"unique Hensel digit");t=choices[0];report.lifts++;
 }
 report.rootResidueChecks+=roots.length;
 report.negative.push({b,p:p0,N:N0,l:l0,u:u0,d:d0,centers});
}
const paperTripellExceptions=[5,19,29,41,103,137,151,191,283,397,487,491,571,709,773,787,877,883,971,983];
const paperTripellPositive=[103,137,191,397,487,491,709,773,787,883,971,983];
const paperModifiedExceptions=[5,7,23,41,83,131,193,227,293,397,401,659,701,787,983];
const paperModifiedPositive=[5,23,41,131,193,227,293,401,659,701,787,983];
for(let [b,E,P] of [[1,paperTripellExceptions,paperTripellPositive],[2,paperModifiedExceptions,paperModifiedPositive]]){
 let target=E.filter(p=>!P.includes(p)).sort((a,b)=>a-b);
 let proven=[...report.positive,...report.negative].filter(r=>r.b===b).map(r=>r.p).sort((a,b)=>a-b);
 assert(String(target)===String(proven),"cohort equality");
}
console.log(JSON.stringify(report));
