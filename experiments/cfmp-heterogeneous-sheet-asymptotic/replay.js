// Exact rational identities for heterogeneous low-pair singular law, actual base cell row 01,02,03,23,13,12.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,F=(a,b=1n)=>{if(!b)throw Error("zero");let d=gcd(a,b);return [a/d,b/d]},A=(x,y)=>F(x[0]*y[1]+x[1]*y[0],x[1]*y[1]),N=x=>F(-x[0],x[1]),S=(x,y)=>A(x,N(y)),M=(x,y)=>F(x[0]*y[0],x[1]*y[1]),D=(x,y)=>F(x[0]*y[1],x[1]*y[0]),sq=x=>M(x,x),eq=(x,y)=>x[0]*y[1]===y[0]*x[1],one=F(1n),two=F(2n),four=F(4n);let checks=0;const ck=x=>{if(!x)throw Error("check "+checks);checks++};
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(i,j)=>E.findIndex(([x,y])=>x===Math.min(i,j)&&y===Math.max(i,j));
function rawparts(row,i){const [u,v]=E[i],[w,z]=[0,1,2,3].filter(j=>j!==u&&j!==v),a=row[idx(u,w)],b=row[idx(u,z)],c=row[idx(v,z)],d=row[idx(v,w)],o=row[idx(w,z)],r=row[i];return [r,o,a,b,c,d]}
function raw2(row,i){let [r,o,a,b,c,d]=rawparts(row,i),v=S(sq(r),one),n=S(A(A(M(a,b),M(c,d)),M(r,A(M(a,c),M(b,d)))),M(v,o)),d1=A(A(v,sq(a)),A(sq(d),M(two,M(r,M(a,d))))),d2=A(A(v,sq(b)),A(sq(c),M(two,M(r,M(b,c)))));return [n,M(d1,d2)]}
function high(row,i){let [r,o,a,b,c,d]=rawparts(row,i);ck(eq(r,one));return S(A(D(A(one,M(a,d)),sq(A(a,d))),D(A(one,M(b,c)),sq(A(b,c)))),D(S(A(M(a,c),M(b,d)),M(two,o)),M(A(a,d),A(b,c))))}
for(let p=10;p<=20;p++)for(let q=10;q<=20;q++){
 let c=F(BigInt(p),20n),d=F(BigInt(q),20n),sum=A(c,d),z=A(one,D(M(two,S(one,c)),sum)),w=A(one,D(M(two,S(one,d)),sum)),row=[z,w,one,one,one,one],den=A(z,w),P=M(A(z,one),A(w,one));
 for(let i=0;i<2;i++){let [n,ds]=raw2(row,i),g=i===0?c:d;ck(eq(sq(n),M(ds,sq(g))));ck(n[0]>0n)}
 ck(eq(high(row,2),D(four,P)));ck(eq(high(row,3),D(A(z,one),A(w,one))));ck(eq(high(row,4),D(A(w,one),A(z,one))));ck(eq(high(row,5),D(P,sq(den))));
 // exact determinant of the two low cosine Jacobian
 let j00=D(M(F(-2n),A(w,one)),sq(den)),j01=D(M(two,S(z,one)),sq(den)),j10=D(M(two,S(w,one)),sq(den)),j11=D(M(F(-2n),A(z,one)),sq(den));ck(eq(S(M(j00,j11),M(j01,j10)),D(F(8n),M(den,sq(den)))));
 // tanh half-length squared identities
 ck(eq(D(S(z,one),A(z,one)),D(S(one,c),A(one,d))));ck(eq(D(S(w,one),A(w,one)),D(S(one,d),A(one,c))));
}
console.log("PASS",checks,"pair panels",121);
