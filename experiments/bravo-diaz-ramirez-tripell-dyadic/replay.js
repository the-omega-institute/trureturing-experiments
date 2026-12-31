// Exact dyadic Tripell completion: actual companion, bilateral recurrence, Hensel digits.
const assert=(b,msg)=>{if(!b)throw Error(msg)};
const mod=(x,m)=>(x%m+m)%m;
const I=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]];
const A=[[0n,1n,0n],[0n,0n,1n],[1n,1n,2n]];
const Ai=[[-1n,-2n,1n],[1n,0n,0n],[0n,1n,0n]];
const eq=(X,Y)=>X.every((r,i)=>r.every((a,j)=>a===Y[i][j]));
function mul(X,Y,m){return X.map(r=>r.map((_,j)=>mod(r.reduce((s,a,k)=>s+a*Y[k][j],0n),m)))}
function pw(n,m){let C=n<0n?Ai:A,R=I;if(n<0n)n=-n;while(n){if(n&1n)R=mul(R,C,m);C=mul(C,C,m);n>>=1n}return R}
function value(n,m){let r=pw(n,m)[0];return mod(r[1]+2n*r[2],m)}
function val2(x){if(!x)return Infinity;let t=0;while(x%2n===0n){x/=2n;t++}return t}
assert(eq(pw(28n,8n),I),"28-step matrix congruence");
assert(eq(pw(28n,16n),[[1n,8n,8n],[8n,9n,8n],[8n,0n,9n]]),"mod16 matrix");
let residues=[];for(let i=0;i<28;i++)residues.push(Number(value(BigInt(i),16n)));
assert(String(residues)==="0,1,2,5,13,1,4,6,1,12,15,11,1,12,4,5,10,13,9,9,8,2,5,4,15,7,1,8","all 28 residues");
assert(value(28n,16n)===8n&&value(27n,16n)===8n,"integer anchor slopes");
assert(value(20n,16n)===8n&&value(48n,16n)===0n,"new-chart affine reduction");
assert(value(0n,16n)===0n&&value(-1n,16n)===0n,"actual zeros");
let theta=0n,levels=[0n],digits=[];
for(let k=1;k<=100;k++){
 let step=2n**BigInt(k-1),m=2n**BigInt(k+3);
 let choices=[theta,theta+step].filter(t=>value(20n+28n*t,m)===0n);
 assert(choices.length===1,"unique Hensel lift at "+k);
 let next=choices[0];digits.push(next===theta?0:1);theta=next;levels.push(theta);
}
assert(levels[6]===45n&&levels[7]===45n,"source exceptional digits");
let a=20n+28n*theta;
assert(mod(a,512n)===256n,"new center exact v2=8");
const M=2n**103n;
function predicted(n){
 let r7=Number(mod(n,7n)),r14=Number(mod(n,14n)),r28=Number(mod(n,28n));
 if([1,3,4,5].includes(r7))return 0;
 if(r14===9)return 2;
 if([2,7].includes(r14))return 1;
 if(r14===0)return 1+val2(n);
 if(r14===13)return 1+val2(n+1n);
 if(r28===6)return 2;
 assert(r28===20,"exhaustive cases");
 return 1+val2(n-a);
}
let signed=0,exceptions=0,oldControls=0;
let [x,y,z]=[value(-20000n,M),value(-19999n,M),value(-19998n,M)];
for(let n=-20000n;n<=20000n;n++){
 let expected=predicted(n);assert(val2(x)===expected,"all-integer formula at "+n);
 if(mod(n,14n)===6n){
  let exc=mod(n,1792n)===1280n;
  assert(exc===(expected!==1+val2(n)),"exact old exceptional support");
  if(exc)exceptions++;else oldControls++;
 }
 [x,y,z]=[y,z,mod(x+y+2n*z,M)];signed++;
}
let depth=0;
for(let j=0;j<90;j++)for(let q of [-5n,-3n,-1n,1n,3n,5n]){
 let t=levels[j+1]^2n**BigInt(j);
 t+=q*2n**BigInt(j+1);
 let n=20n+28n*t;
 assert(val2(value(n,M))===j+3,"arbitrary-depth branch j="+j);
 assert(predicted(n)===j+3,"exact center comparison");
 depth++;
}
console.log({signed,exceptions,oldControls,depth,uniqueHenselLifts:digits.length,thetaMod2_100:String(theta),aMod2_102:String(mod(a,2n**102n)),aMod512:String(mod(a,512n)),thetaMod64:String(levels[6]),residues});
