// Exact rational controls for k>=3 three-level near-isotropy; no floating point.
const F=(a,b=1)=>[BigInt(a),BigInt(b)],A=F(5,4),T=F(93,94),d=F(1,94);
const add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],div=(x,y)=>[x[0]*y[1],x[1]*y[0]],sq=x=>mul(x,x),lt=(x,y)=>x[0]*y[1]<y[0]*x[1],mx=(x,y)=>lt(x,y)?y:x;let n=0;const ck=(x,y)=>{if(!lt(x,y))throw Error('failed '+n);n++},q=x=>F(x,1000),sum=(...xs)=>xs.reduce(add,F(0)),prod=(...xs)=>xs.reduce(mul,F(1));
ck(F(23),mul(F(1,4),add(mul(F(49),F(9,5)),F(6))));ck(F(94),add(mul(F(49),F(9,5)),F(6)));
ck(sq(q(1118)),A);ck(A,sq(q(1120)));ck(sq(q(894)),F(4,5));ck(sub(q(1120),q(894)),q(227)); // sharpen actual sqrt difference via (a-1)/sqrt a
ck(sq(F(1,4)),mul(A,sq(q(225))));
ck(sq(q(863)),F(149,200));ck(F(51,200),sq(q(510)));
const z=q(490);ck(add(sq(div(sub(F(2),div(add(F(1),z),A)),F(2))),F(1,93)),F(1));
const cases=[
[prod(F(2),sq(A),sub(F(1),z)),add(F(1),z)],
[prod(F(2),A,sub(F(1),z)),add(F(1),z)],
[prod(F(2),sub(F(1),z)),add(F(1),div(z,A))],
[prod(A,sub(add(A,F(1)),mul(F(2),z))),add(F(1),z)],
[prod(A,sub(add(A,F(4,5)),mul(F(2),z))),add(F(1),z)],
[prod(A,sub(F(2),prod(F(2),q(894),z))),add(F(1),mul(q(894),z))]
];for(const [e,l]of cases)ck(e,sq(l));
// Numerators are max(positive excess, deficit affine in s^2)+correction.
const rows=[
[1250,2000,0,1700,313,830,2,1630,1000,250,11,1980,17,0,1940],
[1120,2000,120,1700,353,820,160,1460,1000,120,11,1980,15,135,1940],
[1000,2000,225,1700,388,800,300,1140,894,0,11,1980,14,252,1940],
[1000,1788,0,1530,409,790,2,1390,894,0,209,1583,14,0,1740],
[1000,1894,106,1620,396,800,150,1280,894,0,116,1770,14,119,1840]];
for(const r of rows){let [P,R,dr,D,m,v,dv,L,rr,e,b,f,g,h,Dc]=r.map(q);let N=s=>sum(mx(e,sum(b,mul(f,sq(s)))),mul(g,sq(s)),mul(h,s)),M=s=>div(N(s),D);
ck(D,sub(mul(q(863),R),prod(d,P,q(1120))));ck(M(q(510)),m);ck(sq(v),sub(F(4,5),sq(m)));ck(div(sum(prod(d,P,q(450),q(510)),prod(dr,F(2),q(1120))),D),dv);ck(L,prod(T,rr,sub(mul(F(2),v),dv)));
for(let s of [q(190),q(510)])ck(add(F(1,5),mul(F(2),sq(M(s)))),mul(L,s));
ck(Dc,sub(mul(q(981),R),prod(d,P,q(1120))));ck(div(N(q(190)),Dc),q(155));ck(prod(d,P,A),g);if(dr[0]!==0n){if(lt(h,mul(dr,q(1120))))throw Error('dr');n++;}}
// Lower product deficits are checked exactly, allow larger slope.
// HH/HU/HL endpoints P>=1; LL min4/5; LU min894/1000.
for(let [p,b,f]of [[F(1),q(11),q(1980)],[F(4,5),q(209),q(1583)],[q(894),q(116),q(1770)]]){ck(sub(F(1),prod(T,p)),b);ck(prod(F(2),T,p),f);}
ck(sq(q(981)),sub(F(1),sq(q(190))));ck(q(876),mul(q(981),q(894)));ck(mul(q(190),q(1120)),q(213));ck(sq(q(880)),sub(F(4,5),sq(q(155))));
ck(div(add(q(155),mul(q(190),q(1120))),q(894)),q(490));
let ratio=div(prod(q(155),add(F(1),div(q(1120),q(880)))),sub(q(876),div(prod(q(155),q(213)),q(880))));
ck(mul(ratio,add(F(1),mul(d,A))),q(430));ck(prod(q(430),add(F(1),A)),F(1));ck(prod(sq(q(430)),A),F(1));ck(sq(q(190)),F(1,16));console.log("PASS exact rational checks",n);
