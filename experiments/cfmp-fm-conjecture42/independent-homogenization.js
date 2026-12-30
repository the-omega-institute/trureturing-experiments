// Independent integer homogenization, no coefficientwise rational arithmetic.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
function trim(a){a=a.slice();while(a.length>1&&a.at(-1)===0n)a.pop();return a}
function Z(a,d=1n){a=trim(a);if(d<0n){a=a.map(x=>-x);d=-d}let g=a.reduce((v,x)=>gcd(v,x),d);return {a:a.map(x=>x/g),d:d/g}}
const S=(n,d=1n)=>Z([BigInt(n)],BigInt(d)),q=Z([0n,1n]);
const A=(p,q)=>Z(Array.from({length:Math.max(p.a.length,q.a.length)},(_,i)=>(p.a[i]||0n)*q.d+(q.a[i]||0n)*p.d),p.d*q.d);
const N=p=>Z(p.a.map(x=>-x),p.d),D=(p,q)=>A(p,N(q));
function M(p,q){let o=Array(p.a.length+q.a.length-1).fill(0n);for(let i=0;i<p.a.length;i++)for(let j=0;j<q.a.length;j++)o[i+j]+=p.a[i]*q.a[j];return Z(o,p.d*q.d)}
const Q=p=>M(p,p);
const R=S(1,20),K=S(-2809,64200),T=S(32481,6749),one=S(1),two=S(2),three=S(3),four=S(4);
const Cn=D(one,Q(q)),Cd=M(two,q),T3n=D(M(three,q),M(Q(q),q)),T3d=D(one,M(three,Q(q)));
const Xd=A(M(K,T3d),T3n),Xn=A(M(q,Xd),D(T3d,M(K,T3n)));
const Yd=A(Cn,M(two,M(R,q))),Yn=M(two,M(q,A(one,Q(R))));
const Ck=D(Cn,M(K,Cd)),Hn=D(M(Ck,Xd),M(Cd,Xn));
const Fn=A(D(M(Yn,M(Xd,Cd)),M(Xn,M(Yd,Cd))),M(two,M(Cn,M(Xd,Yd))));
const P=D(M(four,M(T,M(A(Q(Cn),Q(Cd)),M(Hn,M(Xd,Q(Yd)))))),M(Q(Fn),Ck));
// Homogenization q=(5+43x)/(100*(1+x)); all coefficients of (1+x)^n p(q)
// are positive iff Bernstein coefficients on [5/100,43/100] are positive.
function mulI(a,b){let c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c}
function powI(a,n){let v=[1n];while(n--)v=mulI(v,a);return v}
function hom(p){let n=p.a.length-1,out=Array(n+1).fill(0n);for(let i=0;i<=n;i++){let c=mulI(powI([5n,43n],i),powI([1n,1n],n-i)),v=p.a[i]*100n**BigInt(n-i);for(let j=0;j<c.length;j++)out[j]+=c[j]*v}return out}
function assert(b,m){if(!b)throw Error(m)}
let summary=[];
for(let [name,p] of [['Hn',Hn],['P',P],['Xd',Xd],['Ck',Ck],['Yd',Yd]]){
const h=hom(p);if(name==='P'){assert(p.a.length===17&&h[0]===0n&&h.slice(1).every(x=>x>0n),'P coefficient signs')}else{assert(h.every(x=>x>0n),name+' coefficient signs')}
summary.push({name,degree:p.a.length-1,zero:h.filter(x=>x===0n).length,positive:h.filter(x=>x>0n).length,coefficientDigits:h.map(x=>String(x).length)});
}
console.log(JSON.stringify({status:'PASS',summary}));
