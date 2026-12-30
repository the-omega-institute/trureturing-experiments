const ck=(b)=>{if(!b)throw Error("compatibility")};const abs=x=>x<0n?-x:x; const gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function det(A){if(!A.length)return 1n;let a=A.map(r=>r.slice()),z=1n,s=1n;for(let k=0;k+1<a.length;k++){let t=k;while(t<a.length&&!a[t][k])t++;if(t===a.length)return 0n;if(t!==k){[a[k],a[t]]=[a[t],a[k]];s=-s}let p=a[k][k];for(let i=k+1;i<a.length;i++){for(let j=k+1;j<a.length;j++){let v=a[i][j]*p-a[i][k]*a[k][j];ck(v%z===0n);a[i][j]=v/z}a[i][k]=0n}z=p}return s*a.at(-1).at(-1)}
function* choose(n,k,i=0,a=[]){if(!k){yield a;return}for(let j=i;j<=n-k;j++)yield* choose(n,k-1,j+1,[...a,j])}

let cases=0,panels=0;
for(let s=0;s<=3;s++)for(let c=0;c<=3;c++)for(let f=c;f<=c+3;f++)for(let B=1n;B<=12n;B++)for(let d=1n;d<=B;d++){
 let rank=s+c;if(!c&&f||(!s||f===c)&&d!==1n||!s&&f===c&&B!==1n||s===1&&c&&f===c+1&&B%d!==0n&&gcd(B,d)!==1n)continue;
 let cols=[],num=[],den=2n*d,y=Array(rank).fill(0n),free=0;
 function col(entries,x){let a=Array(rank).fill(0n);for(let [i,v] of entries)a[i]=v;cols.push(a);num.push(x)}
 function basis(i,v,x){col([[i,v]],x)}
 if(!rank){if(B!==1n)continue;col([],1n);free=1}
 else if(!s){for(let i=0;i<c;i++)basis(i,1n,0n);if(f>c){basis(0,B,0n);while(cols.length<f)basis(0,1n,0n)}}
 else if(f===c){den=2n*(B+1n);basis(0,1n,2n);basis(0,B,2n);y[0]=1n;for(let i=1;i<s;i++){basis(i,1n,B+1n);basis(i,1n,B+1n);y[i]=1n}free=cols.length;for(let i=0;i<c;i++)basis(s+i,1n,0n)}
 else if(s===1&&f===c+1){let W=B%d===0n?B/d:1n,L=B%d===0n?1n:B;den=d*(1n+W);basis(0,d,1n);basis(0,d*W,1n);y[0]=1n;free=2;for(let i=0;i<c;i++)basis(s+i,1n,0n);col([[0,L],[s,1n]],0n)}
 else if(s===1){basis(0,d,1n);basis(0,d,1n);free=2;y[0]=1n;for(let i=0;i<c;i++)basis(s+i,1n,0n);col([[0,B],[s,1n]],0n);col([[0,1n],[s,1n]],0n);while(cols.length<free+f)basis(s,1n,0n)}
 else{for(let j=0;j<2;j++){col([[0,d],[1,-B]],1n)}for(let j=0;j<2;j++)basis(1,1n,d+B%d);for(let i=2;i<s;i++){basis(i,1n,d);basis(i,1n,d);y[i]=1n}free=cols.length;y[0]=1n;y[1]=1n-B/d;for(let i=0;i<c;i++)basis(s+i,1n,0n);col([[0,1n],[s,1n]],0n);while(cols.length<free+f)basis(s,1n,0n)}
 ck(cols.length===free+f&&num.slice(0,free).every(v=>v>0n&&v<den)&&num.slice(free).every(v=>v===0n)); for(let j=0;j<cols.length;j++)ck(cols[j].slice(s).reduce((a,b)=>a+b,0n)===(j<free?0n:j>=free&&cols[j].slice(s).reduce((a,b)=>a+b,0n)>0n?cols[j].slice(s).reduce((a,b)=>a+b,0n):-1n));
 for(let i=0;i<rank;i++)ck(cols.reduce((a,b,j)=>a+b[i]*num[j],0n)===den*y[i]);let mx=0n,g=0n;for(let p of choose(cols.length,rank)){let v=abs(det(Array.from({length:rank},(_,i)=>p.map(j=>cols[j][i]))));mx=mx>v?mx:v;g=gcd(g,v);panels++}ck(mx===B&&g===1n);
 if(s){let freeG=0n;for(let p of choose(free,s)){let v=abs(det(Array.from({length:s},(_,i)=>p.map(j=>cols[j][i]))));freeG=gcd(freeG,v)}ck(freeG===d&&y[0]===1n)}cases++;
}
console.log("PASS",{cases,panels});