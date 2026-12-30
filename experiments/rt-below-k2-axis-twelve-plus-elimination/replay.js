// Exact rational controls for k>=3 three-level near-isotropy; no floating point.
const F=(a,b=1)=>[BigInt(a),BigInt(b)],A=F(5,4),T=F(93,94),d=F(1,94);
const add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],div=(x,y)=>[x[0]*y[1],x[1]*y[0]],sq=x=>mul(x,x),lt=(x,y)=>x[0]*y[1]<y[0]*x[1],mx=(x,y)=>lt(x,y)?y:x;let n=0;const ck=(x,y)=>{if(!lt(x,y))throw Error('failed '+n);n++},q=x=>F(x,1000),sum=(...xs)=>xs.reduce(add,F(0)),prod=(...xs)=>xs.reduce(mul,F(1));
const A2=F(1273,1000),T2=F(83,84),d2=F(1,84),r=q(1129),l=q(886);
ck(F(23),mul(sub(A2,F(1)),add(prod(F(45),add(F(1),div(F(1),A2))),F(4))));ck(F(84),add(prod(F(45),add(F(1),div(F(1),A2))),F(4)));
ck(A2,sq(r));ck(sq(l),div(F(1),A2));ck(sq(sub(A2,F(1))),prod(A2,sq(q(243))));ck(F(51,200),sq(q(505)));
ck(add(sq(div(sub(F(2),div(add(F(1),q(490)),A2)),F(2))),div(d2,T2)),F(1));
const z=q(490);for(const [e,l0]of [[prod(F(2),sq(A2),sub(F(1),z)),add(F(1),z)],[prod(F(2),A2,sub(F(1),z)),add(F(1),z)],[prod(F(2),sub(F(1),z)),add(F(1),div(z,A2))],[prod(A2,sub(add(A2,F(1)),mul(F(2),z))),add(F(1),z)],[prod(A2,sub(add(A2,div(F(1),A2)),mul(F(2),z))),add(F(1),z)],[prod(A2,sub(F(2),prod(F(2),l,z))),add(F(1),mul(l,z))]])ck(e,sq(l0));
// integer sqrt lower approximation with denominator 100000 via bisection
function rootlo(x){let a=0n,b=200001n,scale=100000n;if(x[0]<0n)throw Error("negative root");while(b-a>1n){let c=(a+b)/2n;if(c*c*x[1]<=x[0]*scale*scale)a=c;else b=c;}let y=F(a,scale);if(lt(x,sq(y)))throw Error("bad lower sqrt");return y;}
const rows=[[A2,F(1),F(2),F(0),F(1)],[r,F(1),F(2),q(129),F(1)],[F(1),F(1),F(2),q(243),l],[F(1),div(F(1),A2),mul(F(2),l),F(0),l],[F(1),l,add(F(1),l),q(114),l]];
function bounds(row,s){let [P,p,R,dr,rmin]=row,c=rootlo(sub(F(1),sq(s))),B=sub(mul(c,R),prod(d2,P,r));ck(F(0),B);
let N=sum(mx(sub(P,F(1)),sub(F(1),prod(T2,p,sub(F(1),mul(F(2),sq(s)))))),prod(d2,P,A2,sq(s)),prod(dr,r,s)),M=div(N,B),V=rootlo(sub(div(F(1),A2),sq(M))),Bdiff=sub(mul(c,R),prod(d2,P,F(2),M));ck(F(0),Bdiff);let D=div(add(prod(d2,P,sub(A2,div(F(1),A2)),s),prod(F(2),dr,r)),Bdiff),L=prod(T2,rmin,sub(mul(F(2),V),D));ck(F(0),L);return {M,L,c,V};}
for(let i=175;i<505;i++)for(const row of rows){let {M,L}=bounds(row,q(i+1));ck(add(sub(F(1),div(F(1),A2)),mul(F(2),sq(M))),mul(L,q(i)));}
let M=F(0),s=q(175),c=rootlo(sub(F(1),sq(s)));for(const row of rows)M=mx(M,bounds(row,s).M);let V=rootlo(sub(div(F(1),A2),sq(M))),K=div(prod(M,add(F(1),div(r,V))),sub(mul(l,c),div(prod(M,r,s),V)));
ck(F(0),sub(mul(l,c),div(prod(M,r,s),V)));ck(prod(K,add(F(1),prod(d2,A2)),add(F(1),A2)),F(1));ck(div(add(M,mul(r,s)),l),q(490));ck(sq(s),F(1,16));console.log("PASS",n);
