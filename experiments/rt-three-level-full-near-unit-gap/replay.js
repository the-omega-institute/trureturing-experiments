const trim=p=>{while(p.length>1&&p.at(-1)===0n)p.pop();return p},P=(...a)=>a.map(BigInt),add=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n))),neg=a=>a.map(x=>-x),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let p=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>p[i+j]+=x*y));return trim(p)},sc=(a,n)=>a.map(x=>x*BigInt(n)),sq=a=>mul(a,a),zero=a=>a.every(x=>x===0n),x=P(0,1),one=P(1),ap=P(1,1),am=P(-1,1),x2=sq(x);
const b=[mul(x,ap),sc(x,2),ap],pairs=[[0,0],[0,1],[0,2],[1,1],[1,2],[2,2]];
function poly([i,j],low){const bc=mul(b[i],b[j]),v=mul(x,add(b[i],b[j])),t=mul(sc(ap,2),low?x:one),r=mul(x2,bc),ap2=sq(ap);
return [add(mul(t,sq(v)),mul(r,sq(am))),add(mul(t,sc(mul(v,bc),-2)),sc(mul(r,ap2),-4)),add(mul(t,sq(bc)),sc(mul(r,ap2),4))]}
const high=pairs.map(v=>poly(v,false)),low=pairs.map(v=>poly(v,true));
function resultant(p,q){let [A,B,C]=p,[D,E,F]=q;return sub(sq(sub(mul(A,F),mul(C,D))),mul(sub(mul(A,E),mul(B,D)),sub(mul(B,F),mul(C,E))))}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,prim=p=>{let g=p.reduce(gcd,0n);return g?p.map(x=>x/g):p},evalInt=(p,r)=>p.reduceRight((s,c)=>s*r+c,0n);
function divideRoot(p,r){let q=Array(p.length-1).fill(0n);for(let j=p.length-1;j>0;j--)q[j-1]=p[j]+(q[j]||0n)*r;return trim(q)}
function strip(p){let counts=[];for(let r of [0n,1n,-1n]){let n=0;while(p.length>1&&evalInt(p,r)===0n){p=divideRoot(p,r);n++}counts.push(n)}return[prim(p),counts]}
function prem(a,b){let r=a.slice(),lc=b.at(-1);while(r.length>=b.length&&!zero(r)){const k=r.length-b.length,lcR=r.at(-1);const t=Array(k).fill(0n).concat(sc(b,lcR));r=prim(sub(sc(r,lc<0n?-lc:lc),lc<0n?neg(t):t))}return r}
function sturm(p){let d=p.slice(1).map((x,i)=>x*BigInt(i+1)),s=[p,prim(d)];if(zero(d))return[p];while(true){let r=neg(prem(s.at(-2),s.at(-1)));if(zero(r))break;s.push(prim(r))}return s}
function evalRat(p,n,d){let acc=0n,dp=1n;for(let j=p.length-1;j>=0;j--){acc=acc*n+p[j]*dp;dp*=d}return acc}
function variation(s,n,d){let prev=0,ct=0;for(let p of s){let a=evalRat(p,n,d),sg=a>0n?1:a<0n?-1:0;if(sg){if(prev&&sg!==prev)ct++;prev=sg}}return ct}
const ok=(x,m)=>{if(!x)throw Error(m)};
const expected=[[0,0,0,0,1,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,-1,0,0,0,0],[0,0,0,0,1,0]],degrees=[[2,5,3,5,3,2],[5,0,3,3,0,3],[4,5,0,2,3,3],[6,2,2,0,3,5],[5,-1,5,2,0,5],[6,5,4,6,5,2]];
let panels=0,roots=0,endpoint=0,isolations=0,identities=0;const eq=(a,b)=>zero(sub(a,b));
for(let i=0;i<6;i++)for(let j=0;j<6;j++){const p=resultant(high[i],low[j]);panels++;if(zero(p)){ok(expected[i][j]===-1,'zero row');continue}let [q,counts]=strip(p);ok(q.length-1===degrees[i][j],'degree');ok(evalRat(q,501n,500n)!==0n&&evalRat(q,2n,1n)!==0n,'endpoints');endpoint+=2;let st=sturm(q);const n=variation(st,501n,500n)-variation(st,2n,1n);ok(n===expected[i][j],'Sturm');roots+=n;if(n){ok(evalRat(q,19n,10n)!==0n,'isolation boundary');ok(variation(st,19n,10n)-variation(st,2n,1n)===1,'isolation');isolations++;const wanted=i===0?P(-81,-81,17,25):P(-1,7,1,-31,-16,16);ok(eq(q,wanted)||eq(q,neg(wanted)),'isolated poly')}}
for(const [i,j,kn,kd]of [[0,4,mul(sc(sq(ap),5),P(3,1)),sc(P(6,21,13),2)],[5,4,mul(sq(ap),P(-1,-3,8)),sc(mul(x,P(-2,0,7,3)),2)]]){const [A,B,C]=high[i],[D,E,F]=low[j],den=sub(mul(A,E),mul(B,D)),num=sub(mul(C,D),mul(A,F));ok(eq(mul(num,kd),mul(den,kn)),'K cross');let mon=one;for(let h=0;h<(i===0?7:4);h++)mon=mul(mon,x);const denfac=mul(mul(mul(mon,am),sq(sq(ap))),sc(i===0?P(6,21,13):P(-2,0,7,3),16));ok(eq(den,denfac),'nonzero denominator factor');identities++}
const expectedQ=[P(1,6,1),sc(P(1,4,1),-4),sc(sq(ap),4)],fac=mul(sc(x2,2),sq(ap)),fac2=mul(fac,x2);
for(let i=0;i<3;i++){ok(eq(high[4][i],mul(fac,expectedQ[i])),'identical H');ok(eq(low[1][i],mul(fac2,expectedQ[i])),'identical L');identities+=2}
const A=expectedQ[0],B=expectedQ[1],C=expectedQ[2];ok(zero(add(add(sc(A,4),sc(B,2)),C)),'K2');const k2n=sc(sq(ap),2);ok(zero(add(add(mul(A,sq(k2n)),mul(mul(B,k2n),A)),mul(C,sq(A)))),'second K');identities+=2;
ok(17n*361n*100n+9n*19n*1000n>61n*10000n,'cubic K illegal'); // >=-40+17(1.9)^2+9(1.9)-21
ok(4n*130321n+5n*19n*1000n+3n*10000n>52n*10000n,'quintic K illegal'); // >=4(1.9)^4-8-44+5(1.9)+3
console.log(JSON.stringify({status:'PASS',panels,roots,endpoint,isolations,identities,table:expected,degrees}))
