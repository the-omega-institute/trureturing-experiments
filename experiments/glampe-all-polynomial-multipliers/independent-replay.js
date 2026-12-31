const result=(()=>{

const cases=[[1,-1,3],[-1,-1,3],[2,-4,3],[-2,-4,3],[3,-9,3],[-3,-9,3],[2,-2,4],[-2,-2,4],[4,-8,4],[-4,-8,4],[3,-3,6],[-3,-3,6],[6,-12,6],[-6,-12,6]];
let total=0,admitted=0,zero=0,nonunit=0,unit=0,notCoprime=0;
function gcd(a,b){return b?gcd(b,a%b):a}
function exactTarget(G,k,L){let c=[null,null];for(let j=0;j<L;j++){let x=G[j]**BigInt(k),y=G[k*j];if(x===0n){if(y!==0n)return false;continue}let p=j%2;if(c[p]===null)c[p]=[y,x];else if(c[p][0]*x!==y*c[p][1])return false}
if(c[0]&&c[1]){let [a,b]=c[0],[d,e]=c[1];if(a*e!==d*b&&a*e!==-d*b)return false}
return true}
function unitCriterion(G,k){let m=new Map();for(let j=0;j<6;j+=2){let a=G[j],b=G[k*j];if(m.has(a)&&m.get(a)!==b)return false;m.set(a,b)}return true}
function expected(a,b,r,s,q,k){if(k===1)return true;if(-s===1)return !(k%3===2&&(b===2*r*a||b===-r*a));if(q===3){if(!a)return k%2===1||k%3===0;return (b===0||b===r*a)&&k%6===1}return !a&&k%q===0}
for(let [r,s,q] of cases)for(let a=-5;a<=5;a++)for(let b=-5;b<=5;b++){if(!a&&!b)continue;let L=2*q,G=[BigInt(a),BigInt(b)];for(let j=2;j<36*L;j++)G.push(BigInt(r)*G[j-1]+BigInt(s)*G[j-2]);for(let k=1;k<=36;k++){let act=-s===1?unitCriterion(G,k):exactTarget(G,k,L),exp=expected(a,b,r,s,q,k);if(act!==exp)throw Error([r,s,q,a,b,k,act,exp].join(","));total++;if(act){admitted++;if(Array.from({length:L},(_,j)=>G[j*k]).every(x=>x===0n))zero++;}if(-s===1)unit++;else{nonunit++;if(gcd(k,L)!==1)notCoprime++;}}}
return {cases:cases.length,total,admitted,zero,nonunit,unit,notCoprime};

})();
console.log(JSON.stringify(result));
