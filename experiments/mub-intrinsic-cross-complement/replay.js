// Exact supplementary replay: frame-axis profile, slope equality and generic cross-complement obstruction.
(()=>{
// Exact rational/integer control for intrinsic axis profile theorem.
// Triangles of sqrt(x_i*x_j) are equivalent to Heron discriminant >=0
// for nonnegative squared sides. All positive in these finite samples.
function ck(b,m){if(!b)throw new Error(m)}
function heron(a,b,c){return 2n*(a*b+a*c+b*c)-a*a-b*b-c*c}
function possible(x,N){let a=x[0]*x[1],b=x[1]*x[2],c=x[2]*x[0];let y=x.map(z=>N-z);return heron(a,b,c)>=0n&&heron(y[0]*y[1],y[1]*y[2],y[2]*y[0])>=0n}
let grid=0,feasible=0,near=0,hol=0,boundary=0;
for(let N=2n;N<=50n;N++)for(let a=1n;a<N;a++)for(let b=a;b<N;b++)for(let c=b;c<N;c++){
 grid++;if(!possible([a,b,c],N))continue;feasible++;
 ck(4n*a>=b&&4n*(N-c)>=N-b,"second near-axis");
 ck(4n*(c-a)<3n*N,"strict spread");
}
for(let n=2n;n<=1000n;n++){let N=4n*n;let x=[1n,1n,3n*n];ck(possible(x,N),"sharp open profile");ck(4n*(x[2]-x[0])===3n*N-4n,"sharp approach");near++}
for(let i=0;i<3;i++)for(let h=0;h<3;h++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)if(i!==h&&j!==k){
 let m=((i-h)*(j-k)+12)%3;ck(m!==0,"holonomy nonreal");hol++;
}
for(let eps of [-1,1]){let mod=x=>((x%3)+3)%3;let xs=[mod(eps),0,0];let prod=mod(xs.reduce((a,b)=>a+b,0));let us=xs.map(x=>mod(3*x-prod));ck(us.every(x=>x===mod(-eps)),"central-star sign");
 // exact root sums as coefficients on 1,omega with omega^2=-1-omega
 for(let j=0;j<3;j++){let v=[0,0];for(let k=0;k<3;k++){let z=mod(xs[k]+j*k);if(z===0)v[0]++;else if(z===1)v[1]++;else {v[0]--;v[1]--}}ck(v[0]*v[0]-v[0]*v[1]+v[1]*v[1]===3,"equal Fourier masses");boundary++}
}
console.log(JSON.stringify({grid,feasible,near,hol,boundary}));

})();
(()=>{
// Exact integer arithmetic in Z[s,i]/(s²−3,i²+1).
const z=(a=0,b=0,c=0,d=0)=>[BigInt(a),BigInt(b),BigInt(c),BigInt(d)];
const add=(x,y)=>x.map((v,i)=>v+y[i]);const neg=x=>x.map(v=>-v);const sub=(x,y)=>add(x,neg(y));const conj=x=>[x[0],-x[1],x[2],-x[3]];
function mul(x,y){let r=z();for(let a=0;a<4;a++)for(let b=0;b<4;b++){let f=((a&1)&&(b&1)?-1n:1n)*((a&2)&&(b&2)?3n:1n);r[a^b]+=f*x[a]*y[b]}return r}
const is0=x=>x.every(v=>v===0n);const eq=(x,y)=>is0(sub(x,y));
const real=x=>z(x[0],0,x[2],0), imag=x=>z(x[1],0,x[3],0);
const om=[z(2),z(-1,0,0,1),z(-1,0,0,-1)]; // twice omega^k
const phase=(w,k,e)=>w.map((v,j)=>mul(e===1?v:conj(v),om[k*j%3]));
const corr=(x,y)=>x.reduce((s,v,j)=>add(s,mul(v,conj(y[(j+1)%3]))),z());
const map2=(a,b,f)=>a.map((v,i)=>f(v,b[i]));
const dot=(x,y)=>x.reduce((s,v,i)=>add(s,mul(v,y[i])),z());
function branch(a,b,c,d){
 let F=map2(a,c,(x,y)=>mul(conj(x),y)), G=map2(b,d,(x,y)=>mul(x,conj(y)));
 let H=map2(a,d,(x,y)=>mul(conj(x),y)), K=map2(b,c,(x,y)=>neg(mul(x,conj(y))));
 let rows=[];for(let [f,g] of [[F,G],[H,K]]){let c=add(corr(f,f),corr(g,g)),m=corr(g,f),n=corr(f,g);let x=add(m,n),y=mul(z(0,1),sub(m,n));rows.push([real(x),real(y),neg(real(c))],[imag(x),imag(y),neg(imag(c))])}
 let det=z(), pick=null;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let q=sub(mul(rows[i][0],rows[j][1]),mul(rows[i][1],rows[j][0]));if(!is0(q)){det=q;pick=[rows[i],rows[j]]}}
 if(pick){let [r,s]=pick,X=sub(mul(r[2],s[1]),mul(r[1],s[2])),Y=sub(mul(r[0],s[2]),mul(r[2],s[0]));if(!rows.every(([a,b,c])=>eq(add(mul(a,X),mul(b,Y)),mul(c,det))))return "rank2-inconsistent";return eq(add(mul(X,X),mul(Y,Y)),mul(det,det))?"rank2-circle":"rank2-offcircle"}
 let r=rows.find(([a,b,c])=>!is0(a)||!is0(b));if(!r)return rows.every(x=>is0(x[2]))?"rank0-all":"rank0-empty";
 for(let s of rows){if(!eq(mul(r[0],s[2]),mul(s[0],r[2]))||!eq(mul(r[1],s[2]),mul(s[1],r[2])))return "rank1-inconsistent"}
 // sign of a+b*sqrt(3) exact.
 let test=sub(add(mul(r[0],r[0]),mul(r[1],r[1])),mul(r[2],r[2]));let [A,,B]=test;
 let pos=A>=0n&&B>=0n||A>=0n&&B<0n&&A*A>=3n*B*B||A<0n&&B>0n&&3n*B*B>=A*A;
 return pos?"rank1-circle":"rank1-offcircle";
}
const shape=(p,q,u,v)=>{ // Pythagorean legs p,q at repeated rows, u,v for imaginary ratios; scale common
 let h=BigInt(p*p+q*q),g=BigInt(u*u+v*v);function sqrt(n){let k=0n;while(k*k<n)k++;if(k*k!==n)throw Error("non Pythagorean");return k;}h=sqrt(h);g=sqrt(g);
 // scale 2*h*g: a0=-p*g+i sqrt3*h*u; b0=-q*g+i sqrt3*h*v
 return {a:[z(-BigInt(p)*g,0,0,h*BigInt(u)),z(2n*BigInt(p)*g),z(2n*BigInt(p)*g)],b:[z(-BigInt(q)*g,0,0,h*BigInt(v)),z(2n*BigInt(q)*g),z(2n*BigInt(q)*g)],scale:2n*h*g};
};
let U=shape(3,4,4,3),V=shape(5,12,12,5);
for(let D of [U,V]){for(let i=0;i<3;i++)if(!eq(add(mul(D.a[i],conj(D.a[i])),mul(D.b[i],conj(D.b[i]))),z(D.scale*D.scale)))throw Error("row");if(!is0(corr(D.a,D.a))||!is0(corr(D.b,D.b)))throw Error("correlation")}
V.a=[V.a[1],V.a[0],V.a[2]];V.b=[V.b[1],V.b[0],V.b[2]];
let count={};for(let k=0;k<3;k++)for(let l=0;l<3;l++)for(let m=0;m<3;m++)for(let n=0;n<3;n++)for(let e of [-1,1])for(let f of [-1,1])for(let g of [-1,1])for(let h of [-1,1]){
 let ans=branch(phase(U.a,k,e),phase(U.b,l,f),phase(V.a,m,g),phase(V.b,n,h));count[ans]=(count[ans]||0)+1;
}
if(Object.keys(count).length!==1||count['rank2-inconsistent']!==1296) throw Error('expected all 1296 inconsistent');
console.log(JSON.stringify(count));

})();
