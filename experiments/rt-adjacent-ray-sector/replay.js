const assert=require('node:assert/strict');
function permutations(a){return a.length===0?[[]]:a.flatMap((x,i)=>permutations(a.filter((_,j)=>i!==j)).map(y=>[x,...y]));}
let sectorSets=0,acuteWitnesses=0,orientationRejected=0,orientationAccepted=0;let panels=0,balanced=0,orders=0,accepted=0,tripleCandidates=0,sectorPairs=0;
for(const n of [16,20,24,28,32,36,40,48,64,80]){
 const h=n/2,q=n/4,mod=x=>(x+n)%n,dist=(a,b)=>Math.min(mod(a-b),mod(b-a)),sg=(a,b)=>Math.sign(q-dist(a,b)),det=(a,b)=>Math.sign(h-mod(b-a)),perm=permutations([0,1,2,3]);
 const support=s=>s.every((a,i)=>mod(s[(i+1)%s.length]-a)<h);
 for(let gap=1;gap<q;gap++){
  let others=Array.from({length:n},(_,i)=>i).filter(x=>x>gap&&x!==h&&x!==h+gap&&!(x>h&&x<h+gap));
  for(const c of others){tripleCandidates++;assert(!support([0,gap,c]));}
  for(let i=0;i<others.length;i++)for(let j=i+1;j<others.length;j++){
   const c=others[i],d=others[j];if(dist(c,d)===h)continue;
   const s=[0,gap,c,d];panels++;if(!support(s))continue;balanced++;
   for(const p0 of perm){const p=p0.map(i=>s[i]);orders++;
    if(p.slice(0,3).some((x,k)=>sg(x,p[k+1])>=0))continue;
    if(det(p[0],p[1])!==det(p[2],p[3]))continue;
    let valid=true;
    for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let c=b+1;c<4;c++){
     let ab=sg(p[a],p[b]),bc=sg(p[b],p[c]),ac=sg(p[a],p[c]);
     if(ac<ab||ac<bc||(ab>=0&&bc>=0&&ac<=0)||(ac===0&&(ab===0||bc===0)))valid=false;
     // From either endpoint the radial comparison forbids an outer ray farther
     // on the same open semicircle than the corresponding inner ray.
     for(const [endpoint,outer,inner] of [[p[a],p[c],p[b]],[p[c],p[a],p[b]]]){
      let u=mod(outer-endpoint),v=mod(inner-endpoint);
      if((u<h&&v<h&&u>v)||(u>h&&v>h&&u<v))valid=false;
     }
    }
    if(!valid)continue;accepted++;
    assert.deepEqual([p.indexOf(0),p.indexOf(gap)].sort((a,b)=>a-b),[0,3]);
    // If all actual axes are in a closed quarter-circle, the signed rays can
    // be colored by a representative in that sector and its antipode.
    const rays=[...s,...s.map(x=>mod(x+h))].sort((a,b)=>a-b);
    for(const anchor of rays){
     if(rays.every(x=>mod(x-anchor)<=q||mod(x-anchor-h)<=q)){
      sectorPairs++;assert.fail('sector cannot admit an adjacent endpoint four-ray order');
     }
    }
    // Normalize geometric endpoint 0 first, reversing gauge order if needed.
    const o=p[0]===0?p:[...p].reverse();
    const [a,x,y,b]=o;
    assert(a===0&&b===gap);
    if(x>h){
     assert(x>h+gap&&x<3*q&&y>q+gap&&y<h);
     // Difference vector a−b lies in [−q,gap−q]; y−x lies in [y−q,x−q].
     // Thus all difference-vector dot products strictly negative:
     assert(y-q-(gap-q)>q&&x-q-(-q)<3*q);
     orientationRejected++;
    }else{
     assert(x>q&&x<h&&y>h+gap&&y<3*q+gap);
     orientationAccepted++;
    }
   }
  }
 }
}
// Independent closed-sector existence check on arbitrary projective axis subsets.
for(const n of [12,16,20,24,28,32]){
 const h=n/2,q=n/4,mod=x=>(x+n)%n;
 for(let mask=1;mask<(1<<(q+1));mask++){
  const plus=Array.from({length:q+1},(_,i)=>i).filter(i=>mask&(1<<i));
  if(plus.length<3)continue;sectorSets++;
  let gap=0;
  for(let j=1;j<plus.length;j++){
   if(plus[j]-plus[j-1]<q){gap++;acuteWitnesses++;}
  }
  assert(gap>0);
  const rays=plus.concat(plus.map(x=>x+h));
  // Strict negative adjacency flips sector sign, even on boundary orthogonality.
  for(const a of rays)for(const b of rays){
   const d=Math.min(mod(a-b),mod(b-a));
   if(d>q)assert((a<h)!==(b<h));
  }
 }
}
console.log(JSON.stringify({panels,balanced,orders,accepted,tripleCandidates,sectorPairs,sectorSets,acuteWitnesses,orientationRejected,orientationAccepted}));
