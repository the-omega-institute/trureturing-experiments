// Exact 1D generalized-angle bound for all 65 ternary K4 mask orbits.
// Boundary high/low coshes: (r,s)=(r,3) or (r,r), r>=3; t=3/r in [0,1].
// All comparisons certified by exact BigInt polynomial interval Horner.
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b)),perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(q=>[x,...q])):[[]],P=perm([0,1,2,3]),pa=P.map(p=>E.map(([i,j])=>idx(p[i],p[j]))),Rows=[];for(let k=1;k<729;k++){let L=E.map((_,i)=>Math.floor(k/3**i)%3);if(pa.every(p=>p.reduce((n,j,i)=>n+L[j]*3**i,0)>=k))Rows.push(L)}
const ck=(x,m)=>{if(!x)throw Error(m)},tr=a=>{while(a.length>1&&a.at(-1)===0n)a.pop();return a},A=(a,b)=>tr(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n))),N=a=>a.map(x=>-x),S=(a,b)=>A(a,N(b)),M=(a,b)=>{let x=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)x[i+j]+=a[i]*b[j];return tr(x)},sc=(x,a)=>tr(a.map(v=>x*v)),sq=a=>M(a,a),prod=a=>a.reduce(M,[1n]),sum=a=>a.reduce(A,[0n]),one=[1n],r=[0n,1n],three=[3n];
const transform=a=>tr(a.slice()).map((x,i)=>x*3n**BigInt(i)).reverse(); // polynomial t^deg P(3/t), ascending t order
// Interval exact Horner on [l/B,h/B]. Numerators at each stage scaled by successive B.
function range(a,l,h,B){let lo=a.at(-1),hi=lo,D=1n;for(let i=a.length-2;i>=0;i--){let x=lo>=0n?lo*l:lo*h,y=hi>=0n?hi*h:hi*l;D*=B;lo=x+a[i]*D;hi=y+a[i]*D}return[lo,hi]}
const fac=[1n];for(let k=1;k<=22;k++)fac.push(fac.at(-1)*BigInt(k));
const den=512,CS=10n**9n,floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=Array.from({length:den+1},(_,m)=>{if(m===0)return CS;if(m===den)return -CS;let a=355n*BigInt(m),b=113n*BigInt(den);ck(a*106n<b*333n,"monotone pi range");let num=0n;for(let k=0;k<=11;k++)num+=(-1n)**BigInt(k)*a**BigInt(2*k)*b**BigInt(22-2*k)*(fac[22]/fac[2*k]);return floor(num*CS,b**22n*fac[22])});ck(C.every((x,i)=>i===0||x<C[i-1]),"ordered rigorous cosine lower table");
function raw(L,mode,i){let X=L.map(j=>j===0?one:j===1?r:mode?r:three),[u,v]=E[i],[w,z]=[0,1,2,3].filter(j=>j!==u&&j!==v),R=X[i],a=X[idx(u,w)],b=X[idx(u,z)],c=X[idx(v,z)],d=X[idx(v,w)],o=X[idx(w,z)],q=S(sq(R),one),n=S(sum([M(a,b),M(c,d),M(R,sum([M(a,c),M(b,d)]))]),M(q,o)),D1=sum([q,sq(a),sq(d),sc(2n,prod([R,a,d]))]),D2=sum([q,sq(b),sq(c),sc(2n,prod([R,b,c]))]),D=M(D1,D2);return {n:transform(n),N2:sq(n),D,cache:new Map()}}
let nodes=0,leaves=0,maxdepth=0,tests=0,minmargin=Infinity,worst;
function bound(p,l,h,B){let n=range(p.n,l,h,B),lo=0,hi=den+1;function test(k){if(!k)return true;let c=C[k];if(c>=0n&&n[1]<=0n)return true;if(c<0n&&n[1]>0n)return false;if(!p.cache.has(k))p.cache.set(k,transform(S(sc(c*c,p.D),sc(CS*CS,p.N2))));let z=range(p.cache.get(k),l,h,B);tests++;return c>=0n?z[0]>=0n:z[1]<=0n}
while(hi-lo>1){let k=(lo+hi)>>1;if(test(k))lo=k;else hi=k}return lo}
for(let mode=0;mode<2;mode++)for(let [j,L]of Rows.entries()){
 let ps=L.map((x,i)=>x?raw(L,mode,i):null),req=den*L.reduce((v,x)=>v+(x===1?13:x===2?7:0),0);
 function go(l,h,B,d){nodes++;maxdepth=Math.max(maxdepth,d);let value=0;for(let i=0;i<6;i++)if(L[i])value+=(L[i]===1?45:25)*bound(ps[i],l,h,B);if(value>=req){leaves++;if(value-req<minmargin){minmargin=value-req;worst={mode,j,L,depth:d,l:String(l),h:String(h),B:String(B),value,req}}return}ck(d<40,"unresolved "+JSON.stringify({mode,L,depth:d,l:String(l),h:String(h),B:String(B),value,req}));go(2n*l,l+h,2n*B,d+1);go(l+h,2n*h,2n*B,d+1)}
 go(0n,1n,1n,0)
}
console.log("PASS",{masks:Rows.length,modes:2,nodes,leaves,maxdepth,tests,minmargin,worst});
// Exact reference cap: selected c in [3/2,3], other slots in [1,c]; use endpoint max from actual derivative.
let capNodes=0,capLeaves=0;
function capTransform(p){let d=p.length-1,z=[0n];for(let j=0;j<=d;j++){let B=[1n];for(let k=0;k<j;k++)B=M(B,[3n,3n]);z=A(z,sc(p[j]*2n**BigInt(d-j),B))}return z}
for(let mask=0;mask<16;mask++){let[a,b,c,d]=Array.from({length:4},(_,i)=>mask>>i&1?r:one),q=S(sq(r),one),n=S(sum([M(a,b),M(c,d),M(r,sum([M(a,c),M(b,d)]))]),q),D1=sum([q,sq(a),sq(d),sc(2n,prod([r,a,d]))]),D2=sum([q,sq(b),sq(c),sc(2n,prod([r,b,c]))]);if(mask===15){let id=S(sc(4n,D1),sc(5n,n)),rhs=prod([[3n,-1n],[-3n,2n],[1n,1n]]);ck(id.join()===rhs.join(),"all c factor");continue}
let p=capTransform(S(sc(16n,M(D1,D2)),sc(25n,sq(n))));function go(l,h,B,k){capNodes++;if(range(p,l,h,B)[0]>=0n){capLeaves++;return}ck(k<30,"cap corner unresolved "+mask);go(2n*l,l+h,2n*B,k+1);go(l+h,2n*h,2n*B,k+1)}go(0n,1n,1n,0)
}console.log("CAP PASS",{capNodes,capLeaves});
// Distinct wide pair multiplicity forbidden: shifted numerator coefficients after s=1+u,r=s+v.
const B=(a,b)=>{let z={...a};for(let [k,v]of Object.entries(b))z[k]=(z[k]||0n)+v;return z},BM=(a,b)=>{let z={};for(let [i,x]of Object.entries(a))for(let [j,y]of Object.entries(b)){let[p,q]=i.split(",").map(Number),[r,s]=j.split(",").map(Number),k=(p+r)+","+(q+s);z[k]=(z[k]||0n)+x*y}return z},BN=a=>Object.fromEntries(Object.entries(a).map(([k,v])=>[k,-v])),BS=(a,b)=>B(a,BN(b)),O={"0,0":1n},s0={"0,0":1n,"1,0":1n},r0={...s0,"0,1":1n},list=[["r","r","r","1"],["r","r","s","1"],["r","s","s","s"]];let pcount=0;
for(let L of list)for(let p of P){let[a,b,c,d]=p.map(i=>({r:r0,s:s0,"1":O})[L[i]]),n=BS(B(B(BM(a,b),BM(c,d)),BM(r0,B(BM(a,c),BM(b,d)))),BM(BS(BM(r0,r0),O),s0));ck(Object.values(n).every(x=>x>=0n)&&n["0,0"]>0n,"forbidden flat numerator positive");pcount++}
console.log("FLAT MULTIPLICITY PASS",pcount);
