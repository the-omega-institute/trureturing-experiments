// EXACT fixed point interval exclusion of finite-threshold four support containing global high.
const Q=1000000;let checks=0,nodes=0,leaves=0,maxDepth=0,unres=null;
function int(x){if(!Number.isSafeInteger(x))throw Error("nonexact integer "+x);return x}
function fd(a,b){int(a);int(b);if(b<=0)throw Error("bad denominator");let q=int(Math.floor(a/b));while(int(q*b)>a)q--;while(int((q+1)*b)<=a)q++;return q}
function cd(a,b){return -fd(-a,b)}
function C(n){return [int(n*Q),int(n*Q)]}
function F(n,d){return [fd(int(n*Q),d),cd(int(n*Q),d)]}
function add(a,b){return [int(a[0]+b[0]),int(a[1]+b[1])]}
function sub(a,b){return [int(a[0]-b[1]),int(a[1]-b[0])]}
function mul(a,b){let z=[int(a[0]*b[0]),int(a[0]*b[1]),int(a[1]*b[0]),int(a[1]*b[1])];return [fd(Math.min(...z),Q),cd(Math.max(...z),Q)]}
function div(a,b){if(b[0]<=0)throw Error("bad interval denominator");let x=[int(a[0]*Q),int(a[1]*Q)],L=[fd(x[0],b[0]),fd(x[0],b[1]),fd(x[1],b[0]),fd(x[1],b[1])],U=[cd(x[0],b[0]),cd(x[0],b[1]),cd(x[1],b[0]),cd(x[1],b[1])];return [Math.min(...L),Math.max(...U)]}
function sq(a){if(a[0]>=0)return[fd(int(a[0]*a[0]),Q),cd(int(a[1]*a[1]),Q)];if(a[1]<=0)return[fd(int(a[1]*a[1]),Q),cd(int(a[0]*a[0]),Q)];return[0,cd(Math.max(int(a[0]*a[0]),int(a[1]*a[1])),Q)]}
function isqrt(n){int(n);if(n<0)throw Error("bad sqrt");let a=int(Math.floor(Math.sqrt(n)));while(int(a*a)>n)a--;while(int((a+1)*(a+1))<=n)a++;return a}
function sqrt(a){if(a[1]<0)throw Error("bad interval sqrt");let lo=isqrt(int(Math.max(0,a[0])*Q)),N=int(a[1]*Q),u=isqrt(N);return[lo,int(u*u)===N?u:u+1]}
function absL(a){return a[0]>0?a[0]:a[1]<0?-a[1]:0}
function clip(a,lo,hi){return[Math.max(a[0],lo),Math.min(a[1],hi)]}
function bad(a){return a[0]>a[1]}
const ONE=C(1),TWO=C(2),MAX=F(53,20)[1],MIN=F(377,1000)[0];
function inter(a,b){return clip(a,b[0],b[1])}
function check(box,pos){let [H,B,C0,g,alpha]=box;
// actual alpha=delta/t < 1/[25(1+1/H)+3]
let ac=div(ONE,add(mul(C(25),add(ONE,div(ONE,H))),C(3)))[1];alpha=clip(alpha,0,ac);
let K=Q+2*alpha[1],lo=div(ONE,H)[0],a=pos===1?H:B,b=pos===1?B:C0,c=pos===1?C0:H;
a=clip(a,lo,H[1]);b=clip(b,lo,H[1]);c=clip(c,lo,H[1]);g=clip(g,500000,Math.min(K,a[1],b[1]));
if([a,b,c,g,alpha].some(bad))return null;
let S2=add(add(a,b),mul(TWO,g)),S=sqrt(S2),V2=sub(mul(a,b),sq(g));if(V2[1]<0)return null;
let Rhi=sqrt(H)[1],u=clip(div(add(a,g),S),0,Rhi),w=clip(div(add(b,g),S),0,Rhi),v=clip(div(sqrt(V2),S),pos===1?120000:250000,Rhi);if([u,w,v].some(bad))return null;
let t=div(ONE,add(ONE,alpha)),delta=mul(alpha,t),tg=sub(mul(t,g),ONE);
let xm=div(sub(tg,delta),S),xp=div(add(tg,mul(delta,sq([K,K]))),S),x=clip([xm[0],xp[1]],-420000,45000),xx=x.slice();if(bad(x))return null;
for(let j=0;j<3;j++){
 let yy=sub(c,sq(x));if(yy[1]<0)return null;
 let y=clip(sqrt(yy),440000,Rhi);if(bad(y))return null;
 let AX=clip(sub(mul(u,x),mul(v,y)),-Q,0),BX=clip(add(mul(w,x),mul(v,y)),-Q,K);if(bad(AX)||bad(BX))return null;
 let L=add(ONE,mul(alpha,add(ONE,AX))),zn=sub(sub(mul(L,add(ONE,mul(x,xx))),mul(u,sub(xx,x))),mul(v,y)),zd=add(v,mul(L,y));if(zd[0]<=0)throw Error("positive vertical denominator lost");
 let z=clip(div(zn,zd),440000,Rhi);if(bad(z))return null;
 let d=clip(add(sq(xx),sq(z)),lo,H[1]);if(bad(d))return null;
 let AY=clip(add(mul(u,xx),mul(v,z)),-Q,K),BY=clip(sub(mul(w,xx),mul(v,z)),-Q,0),XY=clip(sub(mul(x,xx),mul(y,z)),-Q,0);if([AY,BY,XY].some(bad))return null;
 let cap=(a,b,g)=>absL(g)>mul([K,K],mul([Math.min(Q,a[1]),Math.min(Q,a[1])],[Math.min(Q,b[1]),Math.min(Q,b[1])]))[1];
 if(cap(a,b,g)||cap(a,c,AX)||cap(b,c,BX)||cap(a,d,AY)||cap(b,d,BY)||cap(c,d,XY))return null;
 if(pos===2&&BX[1]<=500000)return null;
 let br=sub(BX,BY),brr=mul(add(ONE,mul(alpha,add(ONE,BY))),add(ONE,XY));if(br[0]>brr[1]||brr[0]>br[1])return null;
 let xn=inter(x,div(sub(tg,mul(delta,mul(AX,BX))),S)),xxn=inter(xx,div(sub(tg,mul(delta,mul(AY,BY))),S));if(bad(xn)||bad(xxn))return null;
 x=xn;xx=xxn;
}
return [H,pos===1?b:a,pos===1?c:b,g,alpha];
}
const scales=[14,23,23,6,1];
function recurse(B,pos,dep){nodes++;maxDepth=Math.max(maxDepth,dep);let box=check(B,pos);if(box===null){leaves++;return true;}if(dep>=50||nodes>200000){unres={box,pos,dep};return false;}let j=0;for(let i=1;i<5;i++)if(int((box[i][1]-box[i][0])*scales[j])>int((box[j][1]-box[j][0])*scales[i]))j=i;
let [a,b]=box[j],c=fd(a+b,2);if(c===a||c===b)throw Error("small interval");let L=box.slice(),R=box.slice();L[j]=[a,c];R[j]=[c,b];return recurse(L,pos,dep+1)&&recurse(R,pos,dep+1);}
let init=[[1280000,2650000],[377000,2650000],[377000,2650000],[500000,1054000],[0,27000]];
for(let pos of [1,2])if(!recurse(init,pos,0))throw Error("unresolved "+JSON.stringify(unres));
console.log("PASS exact full finite local cover",nodes,leaves,maxDepth);
