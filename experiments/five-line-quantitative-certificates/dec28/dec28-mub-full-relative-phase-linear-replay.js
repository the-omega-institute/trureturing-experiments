// Exact rational/multiquadratic replay of full relative phase-linear gates.
const ab=n=>n<0n?-n:n;
function gcd(a,b){a=ab(a);b=ab(b);while(b){[a,b]=[b,a%b]}return a||1n}
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
const qa=([a,b],[c,d])=>Q(a*d+b*c,b*d),qn=([a,b])=>[-a,b],qs=(a,b)=>qa(a,qn(b)),qm=([a,b],[c,d])=>Q(a*c,b*d),qd=([a,b],[c,d])=>Q(a*d,b*c),qq=a=>qm(a,a),qe=(a,b)=>a[0]===b[0]&&a[1]===b[1],ql=([a,b],[c,d])=>a*d<b*c;
const zq=(a=0,b=0)=>[Q(a),Q(b)],za=(a,b)=>[qa(a[0],b[0]),qa(a[1],b[1])],zn=a=>[qn(a[0]),qn(a[1])],zs=(a,b)=>za(a,zn(b)),zc=a=>[a[0],qn(a[1])],zm=([a,b],[c,d])=>[qs(qm(a,c),qm(b,d)),qa(qm(a,d),qm(b,c))],zsc=(a,b)=>a.map(x=>qm(x,b)),znorm=a=>qa(qq(a[0]),qq(a[1])),zd=(a,b)=>zsc(zm(a,zc(b)),qd(Q(1),znorm(b))),ze=(a,b)=>qe(a[0],b[0])&&qe(a[1],b[1]),zpow=(a,n)=>{let r=zq(1);while(n--)r=zm(r,a);return r};
function cay(k,n,sgn=1){return [Q(sgn*(n*n-k*k),n*n+k*k),Q(sgn*2*k*n,n*n+k*k)]}
const units=[];for(let k=-3;k<=3;k++)for(let n=1;n<=3;n++)for(let s of [-1,1]){let p=cay(k,n,s);if(!units.some(x=>ze(x,p)))units.push(p)}
let pool=[];for(let p of units)for(let d of units){let [C,S]=d;if(!C[0]||!S[0])continue;let K=zsc(zm(zc(d),zpow(zc(p),3)),qn(C)),b=qd(K[1],S),a=qs(K[0],qm(C,b));if(!a[0]||!b[0]||!ql(qq(a),Q(1))||!ql(qq(b),Q(1)))continue;pool.push({p,d,a,b,C,S,q:zm(p,d)})}
let checks=0;const ck=(v,m)=>{checks++;if(!v)throw Error(m)};
let panels=0,shifts=0,rank3=0;
for(let i=0;i<24;i++){
let U=pool[(i*7+3)%pool.length],V=pool[(i*11+17)%pool.length];
if(!U||!V)throw Error("pool too small");
let rad=[Q(3),qs(Q(1),qq(U.a)),qs(Q(1),qq(U.b)),qs(Q(1),qq(V.a)),qs(Q(1),qq(V.b))];
const R=x=>new Map(x[0]?[[0,x]]:[]),N=n=>R(Q(n)),radical=(i,s=1)=>new Map([[1<<i,Q(s)]]);
const add=(...xs)=>{let o=new Map;for(let x of xs)for(let [k,v]of x){let t=qa(o.get(k)||Q(0),v);if(t[0])o.set(k,t);else o.delete(k)}return o};
const neg=x=>new Map([...x].map(([k,v])=>[k,qn(v)])),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let o=new Map;for(let [i,x]of a)for(let[j,y]of b){let r=qm(x,y),common=i&j;for(let k=0;k<rad.length;k++)if(common&(1<<k))r=qm(r,rad[k]);let key=i^j,v=qa(o.get(key)||Q(0),r);if(v[0])o.set(key,v);else o.delete(key)}return o},scale=(a,x)=>mul(a,R(x)),sq=a=>mul(a,a),eq=(a,b)=>sub(a,b).size===0;
const C=x=>x.map(R),I=C(zq(0,1)),ONE=C(zq(1)),ZERO=C(zq());
const ca=(a,b)=>a.map((v,i)=>add(v,b[i])),cn=a=>a.map(neg),cs=(a,b)=>ca(a,cn(b)),cc=a=>[a[0],neg(a[1])],cm=([a,b],[c,d])=>[sub(mul(a,c),mul(b,d)),add(mul(a,d),mul(b,c))],cr=(a,b)=>a.map(x=>mul(x,b)),cns=a=>add(sq(a[0]),sq(a[1])),ce=(a,b)=>eq(a[0],b[0])&&eq(a[1],b[1]),pow=(a,n)=>{let r=ONE;while(n--)r=cm(r,a);return r};
const a=R(U.a),b=R(U.b),c=R(V.a),e=R(V.b),d=C(U.d),f=C(V.d),p=C(U.p),q=C(U.q);
const tsign=i&1?-1:1,ssign=i&2?-1:1,vsign=i&4?-1:1,usign=i&8?-1:1;
const t=radical(1,tsign),s=radical(2,ssign),v=radical(3,vsign),u=radical(4,usign),sqrt3=radical(0);
const m=za([U.a,Q(0)],zsc(U.d,U.b)),n=za([V.a,Q(0)],zsc(V.d,V.b)),lam=C(zsc(zm(U.d,m),qd(Q(-1),U.C))),kap=C(zd(zsc(zm(zm(U.d,zc(V.d)),m),V.C),zsc(n,U.C)));
const X=ca(ONE,cm(cc(d),f)),Y=cs(f,cc(d)),M=ca(cm([t,neg(s)],[v,u]),cm([a,neg(b)],[c,e]));
const B0=add(neg(mul(v,a)),mul(u,b),mul(t,c),neg(mul(s,e))),D0=add(mul(u,a),mul(v,b),neg(mul(s,c)),neg(mul(t,e)));
const A0=[cc(X),[M[0],N(0)],X],F0=[cc(Y),[M[1],N(0)],Y],Bt=[ZERO,[B0,N(0)],ZERO],Dt=[ZERO,[D0,N(0)],ZERO];
const A1=[cm(lam,ca(ONE,cm(cc(d),cc(f)))),ca([c,N(0)],cr(d,e)),ca([a,N(0)],cr(f,b))],
 B1=[ZERO,ca([neg(v),N(0)],cr(d,u)),cs([t,N(0)],cr(f,s))],
 D1=[ZERO,ca([u,N(0)],cr(d,v)),cn(ca([s,N(0)],cr(f,t)))],
 F1=[cm(lam,cs(cc(f),cc(d))),cs([e,N(0)],cr(d,c)),cs(cr(f,a),[b,N(0)])];
function prod(z,w){let out=Array.from({length:5},()=>ZERO);for(let i=0;i<3;i++)for(let j=0;j<3;j++)out[i-j+2]=ca(out[i-j+2],cm(z[i],cc(w[j])));return out}
function area(z,w){let P=prod(z,w);// use 1/(2i) exact
 return P.map((x,i)=>cm(cs(x,cc(P[4-i])),C([Q(0),Q(-1,2)])))}
const gs=(z,w)=>prod(z,z).map((x,i)=>ca(x,prod(w,w)[i])).map((x,i)=>i===2?cs(x,C(zq(6))):x);
const gates=[gs(A0,Bt),gs(Dt,F0),area(A1,B1),area(D1,F1),gs(A1,B1),gs(D1,F1)];
function eval3(z,h){return ca(ca(cm(z[0],cc(h)),z[1]),cm(z[2],h))}
function eval5(z,h){let hs=[pow(cc(h),2),cc(h),ONE,h,pow(h,2)];return z.reduce((r,t,i)=>ca(r,cm(t,hs[i])),ZERO)}
function affine(g,h){let G=ca(g[3],cc(cm(kap,g[4])));return add(g[2][0],scale(cm(G,h)[0],Q(2)))}
const rows=(m,z)=>[add(m,scale(z[0],Q(2))),add(m,neg(z[0]),mul(sqrt3,z[1])),add(m,neg(z[0]),neg(mul(sqrt3,z[1])))];
const mean=x=>scale(add(...x),Q(1,3)),mode=x=>[scale(sub(scale(x[0],Q(2)),add(x[1],x[2])),Q(1,6)),scale(mul(sqrt3,sub(x[1],x[2])),Q(1,6))];
const qp=(A,B)=>[sub(mul(A[0],B[0]),add(mul(A[1],B[1]),mul(A[2],B[2]),mul(A[3],B[3]))),add(mul(A[0],B[1]),mul(A[1],B[0]),sub(mul(A[2],B[3]),mul(A[3],B[2]))),add(mul(A[0],B[2]),mul(A[2],B[0]),sub(mul(A[3],B[1]),mul(A[1],B[3]))),add(mul(A[0],B[3]),mul(A[3],B[0]),sub(mul(A[1],B[2]),mul(A[2],B[1])))];
const qstar=A=>[A[0],...A.slice(1).map(neg)];
const norm4=A=>add(...A.map(sq));
const omega=[R(Q(-1,2)),scale(sqrt3,Q(1,2))],x=rows(a,p),y=rows(b,q);
const sumG=add(gates[0][2][0],gates[1][2][0]);ck(eq(sumG,scale(mul(d[1],f[1]),Q(8))),"constant mean sum");
let sumShift=N(0);
for(let j=0;j<3;j++){
const r=cm(C(V.p),pow(omega,j)),l=cm(r,f),h=cm(cc(p),r),z=rows(c,r),w=rows(e,l);
ck(ce(pow(h,3),kap),"physical cubic");
let W=[];for(let k=0;k<3;k++){let A=[x[k],neg(t),s,y[k]],B=[z[k],neg(v),u,w[k]],WW=qp(qstar(A),B);ck(eq(norm4(A),N(6))&&eq(norm4(B),N(6))&&eq(norm4(WW),N(36)),"actual rows");W.push(WW)}
const coords=[0,1,2,3].map(k=>W.map(v=>v[k])),means=coords.map(mean),modes=coords.map(mode);
[A0,Bt,Dt,F0].forEach((z,k)=>ck(eq(eval3(z,h)[0],means[k])&&eq(eval3(z,h)[1],N(0)),"mean formula"));
[A1,B1,D1,F1].forEach((z,k)=>ck(ce(cm(p,eval3(z,h)),modes[k]),"literal mode formula"));
const actual=[sub(add(sq(means[0]),sq(means[1])),N(6)),sub(add(sq(means[2]),sq(means[3])),N(6)),cm(modes[0],cc(modes[1]))[1],cm(modes[2],cc(modes[3]))[1],sub(add(cns(modes[0]),cns(modes[1])),N(6)),sub(add(cns(modes[2]),cns(modes[3])),N(6))];
gates.forEach((g,k)=>{ck(ce(eval5(g,h),[actual[k],N(0)]),"Laurent gate");ck(eq(affine(g,h),actual[k]),"affine gate");});
ck(eq(add(actual[0],actual[1],scale(add(actual[4],actual[5]),Q(2))),N(0)),"Parseval redundancy");
sumShift=add(sumShift,actual[0],actual[1]);shifts++;
}
ck(eq(sumShift,scale(mul(d[1],f[1]),Q(24))),"three phase mean sum");
panels++;
}
// Synthetic exact rank-one polynomial cubic criterion on rational Gaussian roots.
let rank1=0;for(let h of units)for(let G of units){let z=zm(G,h),kap=zpow(h,3),x=z[0],D=qs(znorm(G),qq(x)),M=qs(qm(Q(3),qq(x)),D),target=zm(zpow(G,3),kap);ck(!ql(D,Q(0))&&qe(target[0],qs(qm(qq(x),x),qm(qm(Q(3),x),D)))&&qe(qq(target[1]),qm(qq(M),D)),"rank one exact criterion");rank1++}
console.log(JSON.stringify({status:"PASS",shapePool:pool.length,panels,shifts,rank1,checks}));