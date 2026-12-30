// Exact all-determinant finite bridge; 8..35 certified separately.
function G(a,b){while(b){[a,b]=[b,a%b]}return a}
let checks=0,scales=0,panels=[];
for(let b=36n;b<=200n;b++){
 let F=[];for(let q=1n;q<=b;q++)for(let a=0n;a<=q;a++)if(G(a,q)===1n)F.push([a,q]);
 F.sort(([a,q],[c,e])=>Number(a*e-c*q));
 let E=F.slice(1).map(([c,e],i)=>[...F[i],c,e]);E.sort((a,b)=>Number(b[1]*b[3]-a[1]*a[3]));
 let j=0n;while(2n**(j+1n)<=b)j++;
 let bound=b*b/2n-b+1n;
 for(let h=2n;h<=b;h++){let W=b/h,H=(W-1n)*(W-2n),sum=(j+1n)*h*W;
 let B=h===2n?sum/2n+2n*H-1n:sum+h*(H-1n);if(B>bound)bound=B;}
 outer:for(let m=1n;m<bound;m++){scales++;for(let [a,q,c,e] of E){checks++;if((m*a+q-1n)/q>m*c/e)continue outer}throw Error("Accepted below universal bound: "+b+" "+m+" "+bound)}
 panels.push([Number(b),Number(bound)]);
}
console.log("PASS finite bridge 36..200",checks,scales,panels.length,panels.filter(([b])=>b%10===0));
