(()=>{

class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let a=n<0n?-n:n,b=d;while(b){const c=a%b;a=b;b=c}this.n=n/a;this.d=d/a;}a(o){return new Q(this.n*o.d+o.n*this.d,this.d*o.d)}neg(){return new Q(-this.n,this.d)}s(o){return this.a(o.neg())}m(o){return new Q(this.n*o.n,this.d*o.d)}j(o){return new Q(this.n*o.d,this.d*o.n)}cmp(o){let a=this.n*o.d-o.n*this.d;return a<0n?-1:a>0n?1:0}num(){return Number(this.n*100000000000000000000n/this.d)/1e20}str(){return this.n+"/"+this.d}}
const q=(n,d)=>new Q(n,d), z=q(0), one=q(1);
const min=arr=>arr.reduce((x,y)=>x.cmp(y)<=0?x:y),max=arr=>arr.reduce((x,y)=>x.cmp(y)>=0?x:y);
class I{constructor(l,u=l){if(l.cmp(u)>0)throw Error("interval");this.l=l;this.u=u}
a(o){return new I(this.l.a(o.l),this.u.a(o.u))}s(o){return new I(this.l.s(o.u),this.u.s(o.l))}
m(o){let p=[this.l.m(o.l),this.l.m(o.u),this.u.m(o.l),this.u.m(o.u)];return new I(min(p),max(p))}
j(o){if(o.l.cmp(z)<=0&&o.u.cmp(z)>=0)throw Error("division");return this.m(new I(one.j(o.u),one.j(o.l)))}sq(){return this.m(this)}
gt(v){return this.l.cmp(v)>0}lt(v){return this.u.cmp(v)<0}inside(l,u){return this.gt(l)&&this.lt(u)}show(){return [this.l.num(),this.u.num()]}}
const ii=(n,d)=>new I(q(n,d)),sum=a=>a.reduce((s,x)=>s.a(x),ii(0));
let count=0; const A=(b,s)=>{count++;if(!b)throw Error("fail "+s)};
const lo=q(96324233818079n,100000000000000n),hi=q(96324233818080n,100000000000000n),T=new I(lo,hi);
const hQ=t=>[t.m(q(35)).s(q(20)).j(q(14)),t.m(q(20)).s(q(5)).j(q(14)),t.m(q(32)).s(q(17)).j(q(14))];
const qs=[q(5,14),q(7,14),q(2,14)], F=t=>hQ(t).map((h,i)=>qs[i].j(h)).reduce((a,b)=>a.a(b),z).s(one);
A(F(lo).cmp(z)>0&&F(hi).cmp(z)<0,"root signs");
const H=[T.m(ii(35)).s(ii(20)).j(ii(14)),T.m(ii(20)).s(ii(5)).j(ii(14)),T.m(ii(32)).s(ii(17)).j(ii(14))];
A(H[1].l.cmp(H[2].u)>0&&H[2].l.cmp(H[0].u)>0,"order");
const r=H.map((x,i)=>new I(qs[i]).j(x));
const floor=(i,j)=>T.m(r[i]).m(r[j]).m(H[i]).j(H[j]);
const L12=floor(1,0),L23=floor(1,2),L13=floor(2,0),s=ii(3,2500);
A(L12.s(s).s(floor(0,1)).gt(q(12,1000)),"reduced floor margin");
const rev=[[ii(0),L12,L13],[L12,ii(0),L23],[L13,L23,ii(0)]];
const M=[[ii(0),L12.s(s),L13.a(s)],[L12,ii(0),L23],[L13,L23.a(s),ii(0)]];
for(const B of [M,rev])for(let i=0;i<3;i++)B[i][i]=r[i].s(sum(B[i]));
const dr=rev.map((a,i)=>a[i].s(r[i].sq()));
const C12=rev[0][1].s(r[0].m(r[1]));
const detRev=dr[0].m(dr[1]).s(C12.sq()); A(detRev.lt(q(-35,1e9)),"rev bad");
const D=M.map((a,i)=>a[i].s(r[i].sq()));for(let i=0;i<3;i++)A(D[i].gt(z),"D>0");
const QQ=Array.from({length:2},(_,i)=>Array.from({length:2},(_,j)=>M[i][j].a(M[j][i]).j(ii(2)).s(sum(r.map((ri,l)=>M[l][i].m(M[l][j]).j(ri))))));
A(QQ[0][0].inside(q(1157,1e6),q(1158,1e6)),"q11");A(QQ[1][1].inside(q(68,1e6),q(69,1e6)),"q22");A(QQ[0][1].inside(q(-237,1e6),q(-236,1e6)),"q12");
const det=QQ[0][0].m(QQ[1][1]).s(QQ[0][1].sq());A(det.gt(q(22507,1e12)),"det");
const bounds=[[0,1,297,178669,178918],[1,2,238,71166,70997],[2,0,944,51816,52751]];
for(const [i,j,b,c,d] of bounds){A(D[i].m(D[j]).gt(q(b,1e6).m(q(b,1e6))),"b");A(M[i][j].m(M[j][i]).gt(q(c,1e6).m(q(c,1e6))),"c");A(r[i].m(r[j]).lt(q(d,1e6)),"d");A(b+c>d,"sum")}
console.log({count, FLo:F(lo).str(),FHi:F(hi).str(),r:r.map(x=>x.show()),D:D.map(x=>x.show()),detRev:detRev.show(),H:QQ.map(a=>a.map(x=>x.show())),det:det.show(),floorGap:L12.s(s).s(floor(0,1)).show()});

})();
(()=>{

const D=1200n;let seed=91782243n;
function rand(n){seed=(1103515245n*seed+12345n)&((1n<<31n)-1n);return Number(seed%BigInt(n))}
const abs=x=>x<0n?-x:x,max=(a,b)=>a>b?a:b;
let totals={panels:0,pass:0,fail:0,hessOnly:0,boundaryOnly:0,both:0,boundaryWitnesses:0,curvatureWitnesses:0,shiftIdentities:0,gateTests:0};
function run(){
 const R=[BigInt(100+rand(501)),BigInt(100+rand(501)),0n];R[2]=D-R[0]-R[1];if(R[2]<100n)return;
 const A=Array.from({length:3},()=>[0n,0n,0n]),d=BigInt(rand(61)-30);
 for(let i=0;i<3;i++){let j=(i+1)%3;const s=R[i]*R[j]/D+BigInt(rand(81)-40);A[i][j]=s+d;A[j][i]=s-d}
 for(let i=0;i<3;i++)A[i][i]=R[i]-A[i][(i+1)%3]-A[i][(i+2)%3];
 if(A.some(row=>row.some(x=>x<=0n)))return;
 for(let i=0;i<3;i++)if(A[i].reduce((a,b)=>a+b)!==R[i]||A.reduce((a,b)=>a+b[i],0n)!==R[i])throw Error("not stationary");
 const P=R[0]*R[1]*R[2], Ap=x=>A.map(a=>a.reduce((s,c,j)=>s+c*x[j],0n));
 const cubic=x=>{const y=Ap(x);return D*y[0]*y[1]*y[2]-R.reduce((s,r,i)=>s+r*r*x[i]*y[(i+1)%3]*y[(i+2)%3],0n)};
 const qform=x=>{const y=Ap(x);return x.reduce((s,v,i)=>s+P*v*y[i]-y[i]*y[i]*(P/R[i]),0n)};
 const H=Array.from({length:2},(_,i)=>Array.from({length:2},(_,j)=>(A[i][j]+A[j][i])*P-2n*R.reduce((s,r,l)=>s+A[l][i]*A[l][j]*(P/r),0n)));
 const hOK=H[0][0]>=0n&&H[1][1]>=0n&&H[0][0]*H[1][1]>=H[0][1]*H[0][1];
 const E=A.map((a,i)=>D*a[i]-R[i]*R[i]);let boundaryOK=E.every(x=>x>=0n),bad=null;
 if(!boundaryOK){bad=E.findIndex(x=>x<0n)}else for(let i=0;i<3;i++){let j=(i+1)%3;
   const a=A[j][i]*E[i]*D,b=E[i]*E[j]+A[i][j]*A[j][i]*D*D-R[i]*R[i]*R[j]*R[j],c=A[i][j]*E[j]*D;
   if(b<0n&&b*b>4n*a*c){bad={i,j,a,b,c};boundaryOK=false;break}
 }
 totals.panels++;
 for(let t=0;t<8;t++){const x=Array.from({length:3},()=>BigInt(rand(41)-20)),a=BigInt(rand(30)-10);
   if(cubic(x.map(v=>v+a))!==cubic(x)+a*qform(x))throw Error("shift");
   totals.shiftIdentities++}
 if(hOK&&boundaryOK){
   totals.pass++;
   for(let i=0;i<13;i++)for(let j=0;j<13-i;j++){let x=[BigInt(i),BigInt(j),BigInt(12-i-j)];
      if(cubic(x)<0n)throw Error("positive criterion but negative");totals.gateTests++}
 }else{
   totals.fail++;
   if(!hOK&&!boundaryOK)totals.both++;else if(!hOK)totals.hessOnly++;else totals.boundaryOnly++;
   if(!boundaryOK){let x=[0n,0n,0n];
      if(typeof bad==="number")x[bad]=1n;else{let {i,j,a,b,c}=bad;if(a>0n){x[i]=-b;x[j]=2n*a}else{x[i]=c+1n;x[j]=1n}}
      if(cubic(x)>=0n)throw Error("failed boundary witness");totals.boundaryWitnesses++;
   }else{
      let x=[0n,0n,0n],a=H[0][0],b=H[0][1],c=H[1][1];
      if(a<0n)x[0]=1n;else if(c<0n)x[1]=1n;else if(a>0n){x[0]=-b;x[1]=a}else{x[1]=1n;x[0]=(b>0n? -1n:1n)*(c+1n)}
      const q=qform(x);if(q>=0n)throw Error("failed hessian witness");
      let shift=abs(cubic(x))/(-q)+1n;for(const v of x)shift=max(shift,-v+1n);x=x.map(v=>v+shift);
      if(cubic(x)>=0n)throw Error("failed translated witness");totals.curvatureWitnesses++;
   }
 }
}
for(let j=0;j<5000;j++)run(); console.log(totals);

})();
