
const ok=(x,m)=>{if(!x)throw Error(m)},gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a},mod=(x,n)=>((x%n)+n)%n;
function powmod(a,r,m){let x=1%m;for(let i=0;i<r;i++)x=mod(x*a,m);return x}
function primeDiv(m){let p=[];for(let i=2;i<=m;i++)if(m%i===0){p.push(i);while(m%i===0)m/=i}return p}
function phi(m){let v=0;for(let j=0;j<m;j++)if(gcd(j,m)===1)v++;return v}
function ord(m){if(m===1)return 1;let a=mod(-2,m),x=a,r=1;while(x!==1){x=mod(x*a,m);r++;ok(r<=m,"ord")};return r}
let results=[],totalPerm=0,totalValid=0,totalClasses=0;
for(let n=1;n<=9;n++){let by=new Map,classes=new Map,count=0,perms=0;let p=Array(n),used=Array(n).fill(false);
function rec(i){if(i===n){perms++;if(!p.every((x,s)=>mod(p[mod(p[x]-1,n)]+1,n)===s))return;count++;let m=1,j=p[0];while(j!==0){j=p[j];m++}ok(n%m===0,"equal orbit lengths");let canon;for(let d=0;d<n;d++){let s=Array.from({length:n},(_,j)=>mod(p[mod(j-d,n)]+d,n)).join(",");if(canon===undefined||s<canon)canon=s}classes.set(canon,m);by.set(m,(by.get(m)||0)+1);return;}for(let x=0;x<n;x++)if(!used[x]){used[x]=true;p[i]=x;rec(i+1);used[x]=false}}rec(0);
let prediction=[];for(let m=1;m<=n;m++)if(n%m===0&&m%2===1){let r=n/m,a=powmod(-2,r,m),pr=primeDiv(m);if(pr.every(p=>mod(a-1,p)===0)){let g=gcd(a-1,m),c=phi(g)/ord(g),l=c*ord(m);ok(Number.isInteger(c)&&c>0&&[...classes.values()].filter(x=>x===m).length===c&&(by.get(m)||0)===l,"class & labelled count");prediction.push([m,r,g,c,l])}}
ok(prediction.reduce((s,x)=>s+x[3],0)===classes.size&&prediction.reduce((s,x)=>s+x[4],0)===count,"total spectrum");totalPerm+=perms;totalValid+=count;totalClasses+=classes.size;results.push({n,perms,count,classes:classes.size,prediction})
}
console.log(JSON.stringify({totalPerm,totalValid,totalClasses,results}));
