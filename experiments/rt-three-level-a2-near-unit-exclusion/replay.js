const ok=x=>{if(!x)throw Error("assert")};function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;const z=g(n,d);return[n/z,d/z]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,Q(-b[0],b[1])),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],le=(a,b)=>!lt(b,a),sq=a=>mul(a,a);let midpoint=0,arc=0,counts=0;
for(let k=1;k<=100;k++){const s=Q(k,500),c2=sub(Q(1),sq(s));ok(lt(sq(s),c2));ok(lt(div(sq(s),c2),Q(1)));midpoint++}
for(let n=24;n<=192;n+=24){const w=n/4;for(let A=0;A<=w;A++)for(let B=A+1;B<=w;B++)for(let J=0;J<=w;J++){ok(Math.abs(2*J-A-B)<=n/2-(B-A));arc++}
for(let h of [1,2]){const total=h===1?n/4:n/12,seq=7-h;ok(h===1?total<(seq-1)*n/16:total<(seq-2)*n/16);counts++}}
ok(lt(Q(22,7*16),Q(1,5)));ok(lt(Q(2,25),Q(1,9)));console.log({midpoint,arc,counts})
