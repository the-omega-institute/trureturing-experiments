// Exact rational positive Bernstein certificate for Frigerio–Moraschini Conjecture 4.2.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let c=a%b;a=b;b=c}return a};
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sub=(a,b)=>add(a,neg(b));
const p0=Q(0),p1=Q(1),one=[p1],q=[p0,p1],poly=x=>[x],trim=p=>{while(p.length>1&&p.at(-1)[0]===0n)p.pop();return p},pa=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>add(a[i]||p0,b[i]||p0))),pn=a=>a.map(neg),ps=(a,b)=>pa(a,pn(b)),pm=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>p0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));return trim(c)},pk=(p,k)=>p.map(x=>mul(x,k)),p2=p=>pm(p,p),ev=(p,x)=>p.reduceRight((s,a)=>add(a,mul(s,x)),p0);
const R=Q(1,20),b=Q(9,160),A=div(sub(p1,mul(R,R)),add(p1,mul(R,R))),B=div(mul(b,b),add(p1,mul(b,b)));
const T=div(mul(B,add(A,p1)),mul(sub(mul(Q(2),A),p1),sub(mul(Q(2),B),sub(p1,A))));
const u=div(sub(mul(T,sub(mul(Q(2),A),p1)),A),sub(p1,A));
const ta=div(mul(Q(2),R),sub(p1,mul(R,R))),K=div(sub(b,ta),add(p1,mul(b,ta)));
const Cn=ps(one,p2(q)),Cd=pk(q,Q(2)),T3n=ps(pk(q,Q(3)),pm(p2(q),q)),T3d=ps(one,pk(p2(q),Q(3)));
const Xd=pa(pk(T3d,K),T3n),Xn=pa(pm(q,Xd),ps(T3d,pk(T3n,K)));
const Yd=pa(Cn,pk(q,mul(Q(2),R))),Yn=pk(q,mul(Q(2),add(p1,mul(R,R))));
const Ck=ps(Cn,pk(Cd,K)),Hn=ps(pm(Ck,Xd),pm(Cd,Xn));
const Fn=pa(ps(pm(pm(Yn,Xd),Cd),pm(pm(Xn,Yd),Cd)),pk(pm(pm(Cn,Xd),Yd),Q(2)));
const P=ps(pk(pm(pm(pm(pa(p2(Cn),p2(Cd)),Hn),Xd),p2(Yd)),mul(Q(4),T)),pm(p2(Fn),Ck));
// P = [4T H−(y−x+2c)^2] × (Cd² Xd² Yd² Ck).
function divideLinear(p,r){let q=Array.from({length:p.length-1},()=>p0);q[q.length-1]=p.at(-1);for(let i=q.length-2;i>=0;i--)q[i]=add(p[i+1],mul(r,q[i+1]));return [q,add(p[0],mul(r,q[0]))]}
const [Pq,rem]=divideLinear(P,R);if(rem[0])throw Error("P(root) != 0");
const bin=(n,k)=>{let a=1n;for(let i=0;i<k;i++)a=a*BigInt(n-i)/BigInt(i+1);return a};
const arr=(p,l,h)=>{let d=sub(h,l),out=Array.from({length:p.length},()=>p0);for(let i=0;i<p.length;i++){let a=[p1];for(let j=0;j<i;j++)a=pm(a,[l,d]);for(let j=0;j<a.length;j++)out[j]=add(out[j],mul(p[i],a[j]))}return out};
const bern=(p,l,h)=>{let a=arr(p,l,h),n=p.length-1;return Array.from({length:p.length},(_,k)=>{let s=p0;for(let i=0;i<=k;i++)s=add(s,mul(a[i],Q(bin(k,i),bin(n,i))));return s})};
const ok=(s,m)=>{if(!s)throw Error(m)}; const lt=(x,y)=>sub(y,x)[0]>0n, eq=(x,y)=>sub(x,y)[0]===0n;
ok(eq(T,Q(32481,6749))&&eq(u,Q(12849,17))&&eq(K,Q(-2809,64200)),'literal exact values');
ok(lt(p1,T)&&lt(T,mul(u,u))&&lt(p1,u)&&lt(B,mul(A,A)),'positive star and long triangle, alpha<beta');
ok(lt(Q(1,2),A)&&lt(sub(p1,A),mul(Q(2),B)),'denominator signs');
ok(eq(A,div(add(u,T),sub(add(u,mul(Q(2),T)),p1))),'actual star cosine');
ok(eq(B,div(mul(T,add(u,p1)),mul(add(sub(u,p1),mul(Q(2),T)),sub(mul(Q(2),u),p1)))),'actual triangle cosine squared');
ok(lt(p0,A)&&lt(A,p1)&&lt(p0,B)&&lt(B,p1),'genuine ordinary cosine signs');
ok(lt(Q(-1,2),K)&&lt(K,p0),'cot S in (-1/2,0)');
const hi=Q(43,100),h2=mul(hi,hi),h4=mul(h2,h2);
const cot4=div(add(sub(p1,mul(Q(6),h2)),h4),mul(mul(Q(4),hi),sub(p1,h2)));
ok(lt(hi,p1)&&lt(cot4,K)&&lt(mul(Q(3),h2),p1),'upper q and tan triple denominators');
ok(P.length===17&&Pq.length===16&&Hn.length===6&&rem[0]===0n,'exact polynomial degrees and zero remainder');
let totals=0;
for(let [name,p] of [['Hn',Hn],['P15',Pq],['Xd',Xd],['Ck',Ck],['Yd',Yd]]){
 const cert=bern(p,R,hi);ok(cert.every(a=>a[0]>0n),'strict whole-interval Bernstein '+name);
 totals+=cert.length;console.log(name,'degree',p.length-1,'all positive',cert.length);
}
console.log('PASS Frigerio–Moraschini Conjecture 4.2 continuum obstruction',T.map(String),u.map(String),K.map(String),totals,'zero remainder',rem.map(String));
