const ck=(x,m)=>{if(!x)throw Error(m)},E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));
const R=[[0,0,1,1,1,0],[0,0,1,1,1,0],[0,0,1,1,1,0],[0,0,1,1,1,0],[1,1,0,0,0,1],[1,1,0,0,0,1],[1,1,0,0,0,1],[1,1,0,0,0,1],[0,1,1,0,1,0],[0,1,1,0,1,0],[2,3,0,0,0,1],[2,3,0,0,0,1],[2,3,0,0,0,1],[2,1,0,0,0,3],[2,1,0,0,0,3],[2,1,0,0,0,3]],P=[[7,3,6,3,[0,2,1,3]],[5,3,4,3,[0,2,1,3]],[15,3,10,3,[1,0,2,3]],[14,3,12,3,[1,0,2,3]],[13,3,11,3,[1,0,2,3]],[9,2,0,0,[2,1,0,3]],[9,1,2,0,[3,0,1,2]],[8,2,3,0,[2,1,0,3]],[8,1,2,1,[3,1,2,0]],[3,2,1,1,[0,2,1,3]],[3,1,0,1,[2,1,0,3]],[2,2,1,2,[1,0,2,3]],[1,0,0,2,[2,1,0,3]],[3,3,2,3,[1,0,2,3]],[1,3,0,3,[0,2,1,3]],[15,1,6,0,[1,0,2,3]],[14,1,11,0,[1,0,2,3]],[13,1,7,1,[2,1,0,3]],[12,0,8,0,[0,1,3,2]],[10,0,4,0,[0,2,1,3]],[9,3,4,2,[1,3,0,2]],[9,0,4,1,[1,2,3,0]],[8,3,5,0,[2,3,1,0]],[7,2,5,1,[0,2,1,3]],[7,0,6,2,[2,1,0,3]],[6,1,5,2,[0,2,1,3]],[15,0,13,0,[0,2,1,3]],[14,0,10,1,[1,0,2,3]],[12,1,11,1,[2,1,0,3]],[15,2,14,2,[1,0,2,3]],[13,2,12,2,[1,0,2,3]],[11,2,10,2,[1,0,2,3]]],shift=new Set([1,7]);
let A=Array.from({length:96},()=>[]),ends=Array.from({length:192},()=>[]);for(let [k,[t,f,u,g,p]]of P.entries())for(let i=0;i<6;i++){let [a,b]=E[i];if(a===f||b===f)continue;let j=idx(p[a],p[b]),x=6*t+i,y=6*u+j;A[x].push([y,k,1]);A[y].push([x,k,-1]);let q=p[a]>p[b]?1:0;for(let v=0;v<2;v++){ends[2*x+v].push([2*y+(v^q),k,1]);ends[2*y+(v^q)].push([2*x+v,k,-1])}}
ck(A.every(a=>a.length===2)&&ends.every(a=>a.length===2),"actual circuit degrees");
// General star raw limit and actual voltage certificate for promoted low2.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,F=(a,b=1n)=>{let d=gcd(a,b);return [a/d,b/d]},ad=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),ng=a=>F(-a[0],a[1]),su=(a,b)=>ad(a,ng(b)),mu=(a,b)=>F(a[0]*b[0],a[1]*b[1]),dv=(a,b)=>F(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]*b[1]===b[0]*a[1],sq=a=>mu(a,a),one=F(1n),two=F(2n),four=F(4n);let algebra=0;const ch=x=>{ck(x,"star arithmetic "+algebra);algebra++};
function raw(row,i){let [u,v]=E[i],[w,z]=[0,1,2,3].filter(j=>j!==u&&j!==v),a=row[idx(u,w)],b=row[idx(u,z)],c=row[idx(v,z)],d=row[idx(v,w)],o=row[idx(w,z)],r=row[i],h=su(sq(r),one),n=su(ad(ad(mu(a,b),mu(c,d)),mu(r,ad(mu(a,c),mu(b,d)))),mu(h,o)),d1=ad(ad(h,sq(a)),ad(sq(d),mu(two,mu(r,mu(a,d))))),d2=ad(ad(h,sq(b)),ad(sq(c),mu(two,mu(r,mu(b,c)))));return [n,mu(d1,d2)]}
function der(row,i){let [u,v]=E[i],[w,z]=[0,1,2,3].filter(j=>j!==u&&j!==v),a=row[idx(u,w)],b=row[idx(u,z)],c=row[idx(v,z)],d=row[idx(v,w)],o=row[idx(w,z)];return su(ad(dv(ad(one,mu(a,d)),sq(ad(a,d))),dv(ad(one,mu(b,c)),sq(ad(b,c)))),dv(su(ad(mu(a,c),mu(b,d)),mu(two,o)),mu(ad(a,d),ad(b,c))))}
// Triangle physical low slots 01,02,12 (complementary high star at3).
const three=F(3n),half=F(1n,2n),sg=a=>a[0]<0n?-1:a[0]>0n?1:0;
let tri=0,inv=0;
for(let i=2;i<=15;i++)for(let j=2;j<=15;j++)for(let k=2;k<=15;k++){
 let [r,s,t]=[i,j,k].map(x=>F(BigInt(x),2n)),row=[r,s,one,one,one,t],D=su(ad(ad(sq(r),sq(s)),ad(sq(t),mu(two,mu(r,mu(s,t))))),one);
 for(let [x,y,z,slot]of [[r,s,t,0],[s,r,t,1],[t,r,s,5]]){let N=su(ad(ad(y,z),one),x),[n,d]=raw(row,slot);ch(eq(sq(n),mu(d,dv(sq(N),D)))&&sg(n)===sg(N));ch(eq(su(D,sq(N)),mu(two,mu(su(x,one),mu(ad(one,y),ad(one,z))))))}
 for(let [x,y,z,slot]of [[r,s,t,2],[s,t,r,3],[r,t,s,4]])ch(eq(der(row,slot),dv(mu(two,ad(one,z)),mu(ad(one,x),ad(one,y)))));
 tri++;
}
for(let i=-9;i<=9;i++)for(let j=-9;j<=9;j++)for(let k=-9;k<=9;k++)if(i+j>0&&i+k>0&&j+k>0){
 let c=[i,j,k].map(x=>F(BigInt(x),10n)),p=ad(ad(mu(c[0],c[1]),mu(c[0],c[2])),mu(c[1],c[2])),K=ad(one,p),D=dv(mu(four,K),mu(ad(c[0],c[1]),mu(ad(c[0],c[2]),ad(c[1],c[2])))),r=c.map((x,i)=>{let [j,k]=[0,1,2].filter(v=>v!==i),v=ad(one,dv(mu(two,su(one,sq(x))),mu(ad(x,c[j]),ad(x,c[k]))));ch(eq(ad(v,one),mu(half,mu(D,ad(c[j],c[k])))));return v}),row=[r[0],r[1],one,one,one,r[2]];
 for(let i=0;i<3;i++){let [n,d]=raw(row,[0,1,5][i]);ch(eq(sq(n),mu(sq(c[i]),d))&&sg(n)===sg(c[i]));}inv++;
}
console.log("PASS", {algebra,tri,inv});
