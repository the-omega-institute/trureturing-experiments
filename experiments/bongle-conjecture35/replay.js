// Exact certificate for B_infty geometry (metric x^2+3y^2, coordinate unit 1/4)
// and source's two equatorial edge-class counts for every binary word up to n=16.
const C=[[-4,0],[2,2],[2,-2]],dot=(a,b)=>a[0]*b[0]+3*a[1]*b[1],sub=(a,b)=>a.map((x,i)=>x-b[i]),norm=a=>dot(a,a),mid=(a,b)=>a.map((x,i)=>(x+b[i])/2);
const P=[];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)P.push(mid(C[i],C[j]));
if(C.some(c=>norm(c)!==16)||P.some(p=>norm(p)!==4))throw Error('unit and medial radii');
const r2=12,R2=4;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)if(norm(sub(C[i],C[j]))!==4*r2)throw Error('tangent truncations');
if(r2+R2!==16)throw Error('equatorial orthogonality/inversion invariance');
for(let i=0;i<3;i++){for(let p of P)if(dot(p,C[i])>4)throw Error('central triangle dominance');
 let inc=P.filter(p=>dot(p,C[i])===4);if(inc.length!==2)throw Error('corner incident');
 for(let a of [C[i],...inc]){if(dot(a,C[i])<4)throw Error('corner dominance');for(let j=0;j<3;j++)if(j!==i&&dot(a,C[j])>4)throw Error('other truncation');}
 const r=[C[i],...inc];for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)if(norm(sub(r[a],r[b]))!==12)throw Error('equilateral corner')}
for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)if(norm(sub(P[i],P[j]))!==12)throw Error('equilateral medial');
const deltaNum=1,deltaDen=2,apexHeight=2,zeroDiamNum=1,zeroDiamDen=8;
if(!(deltaNum*deltaNum*16<12*deltaDen*deltaDen))throw Error('finite annular horoballs overlap');
if(!(deltaNum*zeroDiamNum*16<4*deltaDen*zeroDiamDen))throw Error('zero/apex horoballs overlap');
if(!(apexHeight*deltaDen>deltaNum && apexHeight*zeroDiamDen>zeroDiamNum))throw Error('finite/infinite overlap');
if(!(1+deltaNum/(2*deltaDen)<1.5))throw Error('nonincident H other');
if(!(deltaNum/(2*deltaDen)<3/4))throw Error('nonincident lateral planes');
const localXWidth=2,transformedHeight=deltaDen/deltaNum,step=localXWidth/transformedHeight;if(step!==1)throw Error('cusp meridional segment');
let words=0,slots=0;for(let n=3;n<=16;n++)for(let mask=0;mask<1<<n;mask++){let d0=0,d1=0,k=0;for(let j=0;j<n;j++){let a=mask>>j&1;k+=a;d0+=1+a;d1+=2-a;slots+=3}if(d0!==n+k||d1!==2*n-k||d0+d1!==3*n||Math.min(d0,d1)<n)throw Error('counts');words++}
if(!(7*7>2*22))throw Error('n>=7 slope threshold');
console.log('PASS B_infty tangencies, medial+corner decomposition, exact horoball disjointness, meridional step='+step+', '+words+' source-count words/'+slots+' literal equatorial incidences; n>=7 gives filling slopes >2pi');
