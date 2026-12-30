// Exact reference caps for no-guard overlapping 6m sheet family.
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(z=>z.includes(a)&&z.includes(b)),G=[[0,2,4,11,15,19,24,26,28,31],[1,3,5,6,9,10,12,13,14,17,18,21,22,23,25,27,29,30,32,35],[7,8,16,20,33,34]],L=Array(36);G.forEach((g,i)=>g.forEach(x=>L[x]=i));let R=Array.from({length:6},(_,i)=>L.slice(6*i,6*i+6));
const U=100n,ck=(p,s)=>{if(!p)throw Error(s)};
function raw(r,a,b,c,d,o){let q=r*r-U*U,N=U*(a*b+c*d)+r*(a*c+b*d)-q*o,D1=U*(q+a*a+d*d)+2n*r*a*d,D2=U*(q+b*b+c*c)+2n*r*b*c;ck(D1>0n&&D2>0n,'D');return[N,D1*D2]}
const caps=[260n,101n,300n];
function corners(row,i,target,num,den){let[u,v]=E[i],[w,z]=[0,1,2,3].filter(j=>j!==u&&j!==v),T=[idx(u,w),idx(u,z),idx(v,z),idx(v,w)],O=idx(w,z),r=caps[target];for(let mask=0;mask<16;mask++){let[a,b,c,d]=T.map((j,s)=>row[j]===target?r:((mask>>s)&1)?caps[row[j]]:U),o=row[O]===target?r:U,[N,D]=raw(r,a,b,c,d,o);ck(N<=0n||den*den*N*N<num*num*D,'strict rational raw');}}
let f=0,l=[0,0],h=0;for(let t of [0,4]){ck(R[t].every(z=>z===0||z===1),'triangle only');for(let i=0;i<6;i++)if(R[t][i]===0){corners(R[t],i,0,1n,2n);f++}}
for(let[t,row]of R.entries())for(let i=0;i<6;i++)if(row[i]===2){let weak=t===1&&i===1||t===5&&i===3;corners(row,i,2,...(weak?[18n,25n]:[7n,20n]));l[weak?0:1]++}
for(let row of R)for(let i=0;i<6;i++)if(row[i]===1){corners(row,i,1,1999n,2000n);h++}
function cosLower(a,b,p,q){let n=720n*b**6n-360n*a*a*b**4n+30n*a**4n*b*b-a**6n;ck(n*q>p*720n*b**6n,'lower cosine Taylor');}
cosLower(132n,175n,18n,25n);cosLower(209n,175n,7n,20n);
ck(f===6&&l.join()==='2,4'&&h===20,'counts');console.log('PASS reoptimized no-guard explicit caps',16*(f+l[0]+l[1]+h),f,l,h);
