function ck(b,s){if(!b)throw Error(s)}
function e(x){let b=0;ck(x>0,'valuation positive');while(x%2===0){x/=2;b^=1}return b}
function rem(x,m){return ((x%m)+m)%m}
function rank(w){let z=0n,flip=0;for(let a of w){z=2n*z+BigInt(a^flip);if(a===0)flip^=1}return z}
function phase(a,h){return Array.from({length:h},(_,j)=>e(a+j))}
function update(M,key,v){let q=M.get(key);if(!q)M.set(key,[v,v]);else{if(v<q[0])q[0]=v;if(v>q[1])q[1]=v}}
let depths=0,words=0,classes=0,conditional=0;
for(let h of [1,2,3,4,5,6,7,8,15,16,17,31,32,33,63,64,65,127,128,129]){
 for(let b=0;b<=6;b++){let P=2**b,M=1;while(M<=h||M<P)M*=2;
 let all=new Map(),cond=new Map();
 for(let u=0;u<M;u++){let w=Array.from({length:h},(_,j)=>rem(u-j,M));let future=rem(u+1,M);
  ck(w.filter(x=>x===0).length+Number(future===0)<=1,'single ambiguous index');
  for(let z=0;z<2;z++){let v=rank(w.map(x=>x===0?z:e(x))),t=future===0?z:e(future),r=u%P;update(all,r,v);update(cond,r+':'+t,v);words++}
 }
 let parity=0;
 for(let r=0;r<P;r++){if(r>0&&e(r)===0)parity^=1;
  let flip=(b%2)^parity,dmin=flip?2:1,dmax=flip?1:2;
  let q=all.get(r);ck(q[0]===rank(phase(dmin*P-r,h))&&q[1]===rank(phase(dmax*P-r,h)),'all exact phase order');classes++;
  for(let t=0;t<2;t++){let z=cond.get(r+':'+t);
   if(r<P-1){if(t===e(r+1))ck(z[0]===q[0]&&z[1]===q[1],'fixed next');else ck(!z,'impossible fixed next')}
   else {let d=(t^(b%2))===0?2:3;ck(z[0]===rank(phase(P-r,h))&&z[1]===rank(phase(d*P-r,h)),'conditional negative phase');conditional++}
  }
 }
 depths++;
 }
}
function mm(a,b){return[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]]}
function cmp(a,b){let z=a[0]*b[1]-a[1]*b[0];return z<0n?-1:z>0n?1:0}
function interval(a,h){let T=[1n,0n,0n,1n];for(let z of phase(a,h))T=mm(T,[BigInt(2*z),1n,1n,1n]);
 let u=[T[0]+3n*T[1],T[2]+3n*T[3]],v=[2n*T[0]+T[1],2n*T[2]+T[3]];
 let [lo,hi]=cmp(u,v)<0?[u,v]:[v,u];
 ck(3n*(hi[0]*lo[1]-lo[0]*hi[1])*16n**BigInt(h)<=5n*hi[1]*lo[1]*9n**BigInt(h),'exact contraction bound');
 return [lo,hi]}
const inv=([a,b])=>[[b[1],b[0]],[a[1],a[0]]];
const frac=([a,b])=>[[a[0],a[0]+a[1]],[b[0],b[0]+b[1]]];
const f1=([a,b])=>[[2n*a[0]+a[1],a[0]+a[1]],[2n*b[0]+b[1],b[0]+b[1]]];
function bracket([a,b]){let D=10n**12n;return[(D*a[0]/a[1]).toString(),((D*b[0]+b[1]-1n)/b[1]).toString()]}
let rmin=interval(1,128),rmax=interval(2,128),q=[frac(rmin)],prior=[[2n,7n],[2n,3n],[64n,83n],[52071130n,67519091n]];
let deep=inv(f1(rmin));
for(let j=1;j<=5;j++){let a=2*4**(j-1),Q=inv(interval(a,4*a+128));q.push(Q);
 ck(cmp(Q[0],q[j-1][1])>0,'strict increasing listed pairs');
 // The deep limit shares a very long prefix; use h larger than first difference for a strict interval separation.
 let D=inv(f1(interval(1,4*a+128)));ck(cmp(Q[1],D[0])<0,'strict below deep limit');
}
for(let j=0;j<prior.length;j++)ck(cmp(q[j][0],prior[j])>0,'prior rational lies strictly below exact lower enclosure');
console.log({depths,words,classes,conditional,rmin:bracket(rmin),rmax:bracket(rmax),q: q.map(bracket),deep:bracket(deep),priorChecks:prior.length});
