// EXACT fixed point interval exclusion of additive limit four support containing global high.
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
const ONE=C(1),TWO=C(2),FOUR=C(4),LO=F(5,6)[0],HI=F(34,5)[1];
function check([p,r,T,H],pos,sg3){
 if(p[1]+2*r[1]<2*Q-1)return true;
 let x=sub(ONE,p),z=sub(ONE,r),C1=add(add(sq(x),mul(T,sq(r))),[-1,1]),C3=add(add(sq(z),div(sq(p),T)),[-1,1]);
 if(C1[1]<Q||C3[1]<z[0])return true;
 let minA=div(ONE,H)[0],other=clip(div(C1,H),minA,H[1]);if(bad(other))return true;
 let a1=pos===1?H:other,a2=pos===1?other:H,L1=clip(add(add(a1,a2),mul(TWO,x)),LO,HI);if(bad(L1))return true;
 let L3=clip(div(L1,T),LO,HI);if(bad(L3))return true;
 // actual second pair norms each in [1/H,H], and L3=a3+a4+2z
 L3=clip(L3,2*minA+2*z[0],2*H[1]+2*z[1]);if(bad(L3))return true;
 let S3=clip(sub(L3,mul(TWO,z)),2*minA,2*H[1]);if(bad(S3))return true;
 let D3=sub(sq(S3),mul(FOUR,C3));if(D3[1]<0)return true;
 let R3=sqrt(D3),a3=clip(div(add(S3,mul(C(sg3),R3)),TWO),minA,H[1]),a4=clip(div(sub(S3,mul(C(sg3),R3)),TWO),minA,H[1]);if(bad(a3)||bad(a4))return true;
 let A=[a1,a2,a3,a4];
 let k=(i,j,g)=>absL(g)>1+mul([Q+1,Q+1],mul([Math.min(Q,A[i][1]),Math.min(Q,A[i][1])],[Math.min(Q,A[j][1]),Math.min(Q,A[j][1])]))[1];
 if(k(0,1,x)||k(2,3,z))return true;
 let a=div(mul(p,add(a1,x)),L1),b=div(mul(p,add(a2,x)),L1),c=div(mul(r,add(a3,z)),L3),d=div(mul(r,add(a4,z)),L3);
 if(k(0,3,add(a,d))||k(1,2,add(b,c))||k(0,2,sub(a,c))||k(1,3,sub(d,b)))return true;
 return false;
}
function recurse(B,pos,sg3,dep){nodes++;maxDepth=Math.max(maxDepth,dep);if(check(B,pos,sg3)){leaves++;return true;}if(dep>=50||nodes>1500000){unres={B,pos,sg3,dep};return false;}let j=0;for(let i=1;i<4;i++)if((B[i][1]-B[i][0])*(j===2?8:1)>(B[j][1]-B[j][0])*(i===2?8:1))j=i; // compare widths normalized by 8 for T, 1 others
 // above comparison: width_i / scale_i > width_j / scale_j.
 let [a,b]=B[j],c=fd(a+b,2);if(c===a||c===b)throw Error("small interval");let L=B.slice(),R=B.slice();L[j]=[a,c];R[j]=[c,b];return recurse(L,pos,sg3,dep+1)&&recurse(R,pos,sg3,dep+1);}
let init=[[F(1,8)[0],Q],[499999,Q],[F(3,25)[0],F(41,5)[1]],[F(32,25)[0],F(12,5)[1]]];
for(let pos of [1,2])for(let s3 of [-1,1])if(!recurse(init,pos,s3,0))throw Error("unresolved "+JSON.stringify(unres));
console.log("PASS exact perturbed interval cover",nodes,leaves,maxDepth);
