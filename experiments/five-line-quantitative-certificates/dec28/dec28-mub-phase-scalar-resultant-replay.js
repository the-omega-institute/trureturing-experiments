// Exact Q(sqrt(3),i) replay of scalar norm resultant; no float.
const ab=n=>n<0n?-n:n;function gcd(a,b){a=ab(a);b=ab(b);while(b){[a,b]=[b,a%b]}return a||1n}
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("denom");let g=gcd(a,b);return [a/g,b/g]};
const qa=([a,b],[c,d])=>Q(a*d+b*c,b*d),qn=([a,b])=>[-a,b],qs=(a,b)=>qa(a,qn(b)),qm=([a,b],[c,d])=>Q(a*c,b*d),qd=([a,b],[c,d])=>Q(a*d,b*c),qe=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const R=(a,b=0)=>[Q(a),Q(b)],ra=([a,b],[c,d])=>[qa(a,c),qa(b,d)],rn=a=>a.map(qn),rs=(a,b)=>ra(a,rn(b)),rm=([a,b],[c,d])=>[qa(qm(a,c),qm(Q(3),qm(b,d))),qa(qm(a,d),qm(b,c))],re=(a,b)=>qe(a[0],b[0])&&qe(a[1],b[1]),rr=a=>rm(a,a),rscale=(a,x)=>a.map(v=>qm(v,x));
const C=(a,b=0)=>[R(a),R(b)],ca=(a,b)=>a.map((v,i)=>ra(v,b[i])),cn=a=>a.map(rn),cs=(a,b)=>ca(a,cn(b)),cc=a=>[a[0],rn(a[1])],cm=([a,b],[c,d])=>[rs(rm(a,c),rm(b,d)),ra(rm(a,d),rm(b,c))],ce=(a,b)=>re(a[0],b[0])&&re(a[1],b[1]),ns=z=>ra(rr(z[0]),rr(z[1])),cp=(a,n)=>{let r=C(1);while(n--)r=cm(r,a);return r},cr=(z,r)=>z.map(x=>rm(x,r));
const omega=[[Q(-1,2),Q(0)],[Q(0),Q(1,2)]];
let checks=0,panels=0,complete=0;const ck=(p,m)=>{if(!p)throw Error(m);checks++};
for(let a=-3;a<=3;a++)for(let b=1;b<=3;b++)for(let sign of [-1,1])for(let force of [0,1]){
 let h0=[R(0),R(0)];h0[0][0]=Q(sign*(b*b-a*a),b*b+a*a);h0[1][0]=Q(sign*2*a*b,b*b+a*a);
 let k=cp(h0,3),gs=[];
 for(let i=0;i<5;i++){let G=C((i+1)*(a+2)-b,(i+2)*(b-1)-a);let c=force?rscale(cm(G,h0)[0],Q(-2)):R(i-2+a);gs.push([c,G])}
 let u=R(0),v=C(0);
 for(let [c,G]of gs){u=ra(u,ra(rr(c),rscale(ns(G),Q(2))));v=ca(v,ca(cr(G,rscale(c,Q(2))),cm(cp(cc(G),2),cc(k))))}
 let w=cm(cc(v),cc(k));
 let delta=ra(rs(rr(u),R(0)),R(0));delta=rs(ra(rm(rr(u),u),rscale(cm(k,cp(v,3))[0],Q(2))),rscale(rm(u,ns(v)),Q(3)));
 let det=cs(ca(ca(cp([u,R(0)],3),cm(k,cp(v,3))),cm(cp(k,2),cp(w,3))),cr(cm(cm(k,v),w),rscale(u,Q(3))));
 ck(ce(det,[delta,R(0)]),"determinant real reduction");
 let product=R(1),hit=false;
 for(let j=0;j<3;j++){let h=cm(h0,cp(omega,j)),F=R(0),zero=true;ck(ce(cp(h,3),k),"root");for(let[c,G]of gs){let y=ra(c,rscale(cm(G,h)[0],Q(2)));F=ra(F,rr(y));zero=zero&&re(y,R(0));}ck(ce(ca(ca([u,R(0)],cm(v,h)),cm(w,cp(h,2))),[F,R(0)]),"folded sum square");product=rm(product,F);hit=hit||zero}
 ck(re(delta,product),"det product");ck(re(delta,R(0))===hit,"zero iff gate complete");if(force)ck(hit,"constructed phase");if(hit)complete++;panels++;
}
console.log(JSON.stringify({status:"PASS",panels,complete,checks}));