// Exact Gaussian real-polynomial and rational check of near-maximal MUB mean disk.
const V=["a","b","c","e","t","s","v","u","pr","pi","qr","qi","rr","ri","lr","li","z"]; // z=sqrt(3)
const K=V.length,zero="0".repeat(K);
const con=n=>new Map(n?[[zero,BigInt(n)]]:[]);
const variable=n=>new Map([[zero.slice(0,V.indexOf(n))+"1"+zero.slice(V.indexOf(n)+1),1n]]);
const add=(...ps)=>{let r=new Map;for(let p of ps)for(let [k,v]of p){let z=(r.get(k)||0n)+v;if(z)r.set(k,z);else r.delete(k)}return r};
const neg=p=>new Map([...p].map(([k,v])=>[k,-v]));
const sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>{let r=new Map;for(let [ka,x]of a)for(let [kb,y]of b){let d=[...ka].map((v,i)=>+v+(+kb[i])),n=x*y;if(d[K-1]>=2){n*=3n**BigInt(Math.floor(d[K-1]/2));d[K-1]%=2}let k=d.join(""),v=(r.get(k)||0n)+n;if(v)r.set(k,v);else r.delete(k)}return r};
const scale=(n,a)=>mul(con(n),a), sq=a=>mul(a,a);
const eq=(a,b)=>sub(a,b).size===0;
const ck=(q,msg)=>{if(!q)throw Error(msg);checks++;};
let checks=0;
const [a,b,c,e,t,s,v,u,pr,pi,qr,qi,rr,ri,lr,li,z]=V.map(variable);
const CP=(A,B)=>[sub(mul(A[0],B[0]),mul(A[1],B[1])),add(mul(A[0],B[1]),mul(A[1],B[0]))];
const CJ=A=>[A[0],neg(A[1])], CA=(A,B)=>A.map((x,i)=>add(x,B[i])), CS=A=>add(sq(A[0]),sq(A[1]));
const rows=(mean,re,im)=>[add(mean,scale(2,re)),add(mean,neg(re),mul(z,im)),sub(sub(mean,re),mul(z,im))];
const x=rows(a,pr,pi),y=rows(b,qr,qi),zz=rows(c,rr,ri),w=rows(e,lr,li);
const QP=(A,B)=>[
 sub(mul(A[0],B[0]),add(mul(A[1],B[1]),mul(A[2],B[2]),mul(A[3],B[3]))),
 add(mul(A[0],B[1]),mul(A[1],B[0]),sub(mul(A[2],B[3]),mul(A[3],B[2]))),
 add(mul(A[0],B[2]),mul(A[2],B[0]),sub(mul(A[3],B[1]),mul(A[1],B[3]))),
 add(mul(A[0],B[3]),mul(A[3],B[0]),sub(mul(A[1],B[2]),mul(A[2],B[1])))];
const QS=A=>[A[0],...A.slice(1).map(neg)];
let W=[0,1,2].map(i=>QP(QS([x[i],neg(t),s,y[i]]),[zz[i],neg(v),u,w[i]]));
let meanSum=[0,1,2,3].map(j=>add(...W.map(row=>row[j])));
const PU=[sub(pr,qi),add(pi,qr)], QU=[add(pr,qi),sub(pi,qr)];
const PV=[sub(rr,li),add(ri,lr)], QV=[add(rr,li),sub(ri,lr)];
const M=CA(CP([t,neg(s)],[v,u]),CP([a,neg(b)],[c,e]));
const R=CA(CP(CJ(PU),PV),CP(QU,CJ(QV))), AF=CA(M,R);
const B=add(neg(mul(v,a)),mul(u,b),mul(t,c),neg(mul(s,e)));
const D=add(mul(u,a),mul(v,b),neg(mul(s,c)),neg(mul(t,e)));
[AF[0],B,D,AF[1]].forEach((q,j)=>ck(eq(meanSum[j],scale(3,q)),"mean quaternion "+j));
const S=sub(mul(pr,qi),mul(pi,qr)), T=sub(mul(rr,li),mul(ri,lr));
const C=add(mul(pr,qr),mul(pi,qi)), E=add(mul(rr,lr),mul(ri,li));
const Utot=add(sq(pr),sq(pi),sq(qr),sq(qi)),Vtot=add(sq(rr),sq(ri),sq(lr),sq(li));
ck(eq(CS(PU),sub(Utot,scale(2,S))),"PU major/minor");ck(eq(CS(QU),add(Utot,scale(2,S))),"QU major/minor");
ck(eq(CS(PV),sub(Vtot,scale(2,T))),"PV major/minor");ck(eq(CS(QV),add(Vtot,scale(2,T))),"QV major/minor");
ck(eq(add(sq(C),sq(S)),mul(add(sq(pr),sq(pi)),add(sq(qr),sq(qi)))),"covariance unit");
ck(eq(add(sq(E),sq(T)),mul(add(sq(rr),sq(ri)),add(sq(lr),sq(li)))),"covariance unit V");
ck(eq(add(sq(add(neg(mul(v,a)),mul(u,b))),sq(add(mul(u,a),mul(v,b)))),mul(add(sq(v),sq(u)),add(sq(a),sq(b)))),"BD U matrix norm");
ck(eq(add(sq(sub(mul(t,c),mul(s,e))),sq(neg(add(mul(s,c),mul(t,e))))),mul(add(sq(t),sq(s)),add(sq(c),sq(e)))),"BD V matrix norm");
const f=(n,d=1)=>[BigInt(n),BigInt(d)],Fadd=([a,b],[c,d])=>[a*d+b*c,b*d],Fsub=([a,b],[c,d])=>[a*d-b*c,b*d],Fmul=([a,b],[c,d])=>[a*c,b*d],Flt=([a,b],[c,d])=>a*d<c*b,Fsq=a=>Fmul(a,a),Fsum=(...a)=>a.reduce(Fadd,f(0));
ck(Flt(Fmul(f(9,64),Fadd(f(1),f(5,11))),Fsq(f(5,11))),"covariance cutoff");
ck(Flt(f(64,81),f(96,121)),"sine bound");ck(Flt(f(49,64),f(55,64)),"intercept floor");
ck(Flt(f(2),Fsq(f(10,7))),"sqrt2 upper");ck(Flt(Fsum(f(9,64),Fmul(Fmul(f(8,15),f(10,7)),f(18,64))),f(9,25)),"M error");
ck(Flt(Fsq(f(12,5)),f(6))&&Flt(Fsq(f(11,5)),f(39,8)),"corner sqrt lower");
ck(Flt(Fadd(f(45,184),f(9,25)),f(5,8)),"total error");
ck(Flt(f(6),Fsq(f(49,20)))&&Flt(Fsq(f(49,20)),f(31,5)),"small d lower");
ck(Flt(Fsq(f(39,16)),f(6))&&Flt(Fsq(f(9,4)),f(6)),"d upper/large lower");
ck(Flt(f(25,8),f(32,9))&&Flt(f(4),f(35,8)),"same-hand contradictions");
ck(Flt(Fsum(f(20,11),f(5,8)),f(49,20)),"opposite-hand contradiction");
for(let t of [-1,1])for(let s of [-1,1])for(let v of [-1,1])for(let u of [-1,1]){
 let real=t*v+s*u,imag=t*u-s*v;ck((Math.abs(real)===2&&imag===0)||(real===0&&Math.abs(imag)===2),"axis intercept");}
console.log(JSON.stringify({status:"PASS",checks,symbolic:12,rational:11,axisSigns:16}));