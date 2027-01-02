const mod=(x,m)=>(x%m+m)%m;
function ck(b,s){if(!b)throw Error(s)}
function tm(n){let s=1;for(;n;n=Math.floor(n/2))if(n%2)s=-s;return s}
function pred(n,Q){let P=8*Q;for(let c of [0,3,-6,-3]){let u=(n-c)/P;if(!Number.isInteger(u))continue;
 if(c>=0){if(u>=0&&tm(Math.floor(u/2))===1)return [true,u,c]}
 else if(u>=1&&tm(Math.floor((u-1)/2))===-1)return [true,u,c]
 }return [false,0,0]}
let tau=1n,xi=3n,M=[];for(let j=0;j<6;j++){let m=tau*tau+2n;M.push(m);[tau,xi]=[tau*m*xi,(tau*xi)**2n+2n]}
const N=65536, L=N-4,D=2*4**6;
let H=M.map(m=>{let h=[0n,1n];for(let n=2;n<N;n++)h.push(mod(BigInt(tm(n))*h[n-1]+h[n-2],m));return h});
let origin=0,checks=0,initial=0,counts=Array(64).fill(0),hist=Array(7).fill(0),single=Array(6).fill(0);
for(let n=0;n<N;n++){
 let bits=0,preds=[];for(let j=0;j<6;j++){let p=pred(n,4**j);preds.push(p);let z=H[j][n]===0n;ck(p[0]===z,'literal zero index');if(z)bits|=1<<j;origin++}
 if(n<4)continue;
 let pop=bits.toString(2).replace(/0/g,'').length;
 if(pop>=2){ck(bits===(1<<pop)-1,'initial segment law');initial++}
 if(pop===1)single[Math.log2(bits)]++;
 hist[pop]++;
 for(let mask=1;mask<64;mask++){
  let J=31-Math.clz32(mask),many=(mask&(mask-1))!==0,expected=preds[J][0]&&(!many||preds[J][1]%2===0);
  let actual=(bits&mask)===mask;ck(actual===expected,'all subset joint criterion');counts[mask]+=Number(actual);checks++;
 }
}
for(let mask=1;mask<64;mask++){
 let J=31-Math.clz32(mask),many=(mask&(mask-1))!==0,den=4**(J+1)*(many?2:1);
 ck(Math.abs(counts[mask]*den-L)<=32*den,'finite intersection density count bound')
}
let expectUnion=D/4;for(let j=1;j<6;j++)expectUnion+=D/(2*4**(j+1));
ck(Math.abs((L-hist[0])*D-L*expectUnion)<=6*32*D,'finite union density');
ck(Math.abs(single[0]*D-L*D*(7/32))<=64*D,'singleton0');
for(let j=1;j<6;j++)ck(Math.abs(single[j]*D-L*D/(2*4**(j+1)))<=64*D,'singleton j');
for(let k=2;k<=6;k++){let q=D/(2*4**k);if(k<6)q-=D/(2*4**(k+1));ck(Math.abs(hist[k]*D-L*q)<=64*D,'finite family count law')}
console.log({moduli:M.length,lastDigits:M.at(-1).toString().length,origin,checks,initial,subsets:63,hist,single,singleZeroCounts:M.map((m,j)=>counts[1<<j]),finiteUnion:expectUnion+'/'+D});
