// Exact no-opposite low-mask corners, explicit uniform caps R=8, H=11/10.
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(z=>z.includes(a)&&z.includes(b)),U=10n,ck=(p,s)=>{if(!p)throw Error(s)};
function raw(r,a,b,c,d,o){let q=r*r-U*U,N=U*(a*b+c*d)+r*(a*c+b*d)-q*o,D1=U*(q+a*a+d*d)+2n*r*a*d,D2=U*(q+b*b+c*c)+2n*r*b*c;ck(D1>0n&&D2>0n,'D');return[N,D1*D2]}
let mc=0,ct=[0,0,0];for(let mask=0;mask<64;mask++){let L=Array.from({length:6},(_,i)=>mask>>i&1);if(L.some((x,i)=>x&&L[(i+3)%6]))continue;mc++;let n=L.reduce((a,b)=>a+b,0),star=n===3&&[0,1,2,3].some(v=>E.every((e,i)=>!L[i]||e.includes(v)));ck(n<=3,'pairwise intersecting');for(let i=0;i<6;i++){let r=L[i]?80n:11n,cat=L[i]?(star?0:1):2,[num,den]=[[8n,15n],[3n,10n],[9951n,10000n]][cat],[u,v]=E[i],[w,z]=[0,1,2,3].filter(j=>j!==u&&j!==v),T=[idx(u,w),idx(u,z),idx(v,z),idx(v,w)];for(let k=0;k<16;k++){let[a,b,c,d]=T.map((j,s)=>((k>>s)&1)?(L[j]?80n:11n):10n),[N,D]=raw(r,a,b,c,d,10n);ck(N<=0n||den*den*N*N<num*num*D,'raw cap');ct[cat]++}}}
function cosineLower(a,b,p,q){let n=720n*b**6n-360n*a*a*b**4n+30n*a**4n*b*b-a**6n;ck(n*q>p*720n*b**6n,'Taylor lower');}
cosineLower(176n,175n,8n,15n);cosineLower(44n,35n,3n,10n);
ck(64n**2n*98n*49n>44n**2n*10000n,'64 angles >2pi');
ck(mc===27&&ct.reduce((a,b)=>a+b,0)===2592,'all masks');
console.log('PASS no-opposite absolute cap K64',mc,ct);
