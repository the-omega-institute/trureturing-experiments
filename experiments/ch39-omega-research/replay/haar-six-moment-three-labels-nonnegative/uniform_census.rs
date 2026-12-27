// Coset-uniform ("one-sided K-uniform") symmetric laws for three rational unit labels: exhaustive census by frames.
// usage: uniform_census NMAX out_file      (all labels whose denominator has odd part <= NMAX)
//
// A label y enters a coset-uniform law only through its frame y T.  With f = xyz and g = x^2 + w y^2 + w^2 z^2 (w = primitive cube root of 1)
// such a law gives  sum_{x=0..3} gamma_x g^{y_x} = 0  (y_0 = 1, gamma_x in Q(w)) and B_x = -Tr(gamma_x w^{-e_x}) is the total weight of label x.
// If gamma_x = 0 the label carries no weight, so it is enough to list the triples with g^{y_3} in span(g^1, g^{y_1}, g^{y_2}) (and pairs, singles);
// this is tested modulo a prime P = 1 mod 3: independence modulo P implies independence over Q(w).
// Every listed triple is then tested with all 27 coset types in the full 14 x 6 system modulo P: rank 6 modulo P excludes a law over Q.
use std::io::Write; use std::collections::{HashMap,BTreeMap};
const P:u64=1073741827; // 2^30+3, prime, = 1 mod 3
type M3=[[u64;3];3];
fn md(a:i64)->u64{ a.rem_euclid(P as i64) as u64 }
fn pw(mut b:u64,mut e:u64)->u64{ let mut r=1; while e>0{ if e&1==1{r=r*b%P;} b=b*b%P; e>>=1; } r }
fn inv(a:u64)->u64{ pw(a,P-2) }
fn mm(a:&M3,b:&M3)->M3{ let mut r=[[0;3];3]; for i in 0..3{for j in 0..3{ let mut s=0; for k in 0..3{s+=a[i][k]*b[k][j]%P;} r[i][j]=s%P; }} r }
fn tr(a:&M3)->M3{ let mut r=[[0;3];3]; for i in 0..3{for j in 0..3{r[i][j]=a[j][i];}} r }
type Q=[i64;4];
fn qm(a:&Q,b:&Q)->Q{ [a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]] }
fn qc(a:&Q)->Q{ [a[0],-a[1],-a[2],-a[3]] }
fn gcd(a:i64,b:i64)->i64{ if b==0{a.abs()}else{gcd(b,a%b)} }
fn prim(q:&Q)->Q{ let g=q.iter().fold(0,|g,x|gcd(g,*x)); let s=q.iter().find(|x|**x!=0).unwrap().signum(); let mut r=[0;4]; for i in 0..4{r[i]=q[i]/g*s;} r }
fn rot(q:&Q)->M3{ let (w,x,y,z)=(q[0],q[1],q[2],q[3]); let n=inv(md(w*w+x*x+y*y+z*z)); let s=|a:i64|md(a)*n%P;
  [[s(w*w+x*x-y*y-z*z),s(2*(x*y-w*z)),s(2*(x*z+w*y))],[s(2*(x*y+w*z)),s(w*w-x*x+y*y-z*z),s(2*(y*z-w*x))],[s(2*(x*z-w*y)),s(2*(y*z+w*x)),s(w*w-x*x-y*y+z*z)]] }
// psi, D0, D1 and the twelve functions of types (0,j); symmetrised  F(R)+F(R^T)
fn rest(r:&M3)->[u64;15]{ let t=tr(r); let mut out=[0u64;15]; let per=|r:&M3|{ let mut s=0; for q in [[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]]{ s+=r[0][q[0]]*r[1][q[1]]%P*r[2][q[2]]%P; } s%P }; let sq=|r:&M3,i:usize,j:usize|r[i][j]*r[i][j]%P;
  out[0]=(2+2*P-per(r)-per(&t))%P; out[1]=(sq(r,2,2)+P-sq(r,1,1))*2%P; out[2]=(sq(r,0,0)+P-sq(r,1,1))*2%P; let mut n=3;
  for j in 0..3{ for i in 0..2{ let g=|r:&M3|r[i][(j+1)%3]*r[i][(j+2)%3]%P; out[n]=(g(r)+g(&t))%P; n+=1; }
    let c1=|r:&M3|{ let mut s=0; for a in 0..3{ s+=r[a][j]*r[(a+1)%3][(j+1)%3]%P*r[(a+2)%3][(j+1)%3]%P; } s%P }; out[n]=(c1(r)+c1(&t))%P; n+=1; let c=|r:&M3|r[0][j]*r[1][j]%P*r[2][j]%P; out[n]=(c(r)+c(&t))%P; n+=1; } out }
fn rank14(cols:&[[u64;15]])->(usize,bool){ let mut m=cols.to_vec(); let n=m.len(); let mut r=0; for c in 1..15{ if r==n{break;} let mut i=r; while i<n&&m[i][c]==0{i+=1;} if i==n{continue;} m.swap(r,i); let u=inv(m[r][c]); let pv=m[r]; for k in r+1..n{ if m[k][c]!=0{ let g=P-m[k][c]*u%P; for j in 0..15{ m[k][j]=(m[k][j]+g*pv[j])%P; } } } r+=1; } (r,m[r..].iter().any(|x|x[0]!=0)) }
fn annih(v:&[[u64;5]])->(usize,Vec<[u64;5]>){ // rank of the rows and a basis of the annihilator in F_P^5
  let mut m=v.to_vec(); let mut r=0; let mut piv=vec![]; for c in 0..5{ let mut i=r; while i<m.len()&&m[i][c]==0{i+=1;} if i>=m.len(){continue;} m.swap(r,i); let u=inv(m[r][c]); for j in 0..5{m[r][j]=m[r][j]*u%P;} let pv=m[r]; for k in 0..m.len(){ if k!=r&&m[k][c]!=0{ let g=P-m[k][c]; for j in 0..5{m[k][j]=(m[k][j]+g*pv[j])%P;} } } piv.push(c); r+=1; if r==m.len(){break;} }
  let mut out=vec![]; for f in 0..5{ if piv.contains(&f){continue;} let mut w=[0u64;5]; w[f]=1; for (i,&c) in piv.iter().enumerate(){ w[c]=(P-m[i][f])%P; } out.push(w); } (r,out) }
fn main(){ let a:Vec<String>=std::env::args().collect(); let nmax:i64=a[1].parse().unwrap(); let mut fo=std::io::BufWriter::new(std::fs::File::create(&a[2]).unwrap()); let t0=std::time::Instant::now();
  let om={ let mut x=2; loop{ let w=pw(x,(P-1)/3); if w!=1{break w;} x+=1; } }; assert!((1+om+om*om%P)%P==0);
  // T, O (conjugations) and the frames y T with y = integer quaternion of norm n^2, n odd
  let mut t12:Vec<Q>=vec![[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]]; for s in 0..8{ t12.push([1,if s&1==0{1}else{-1},if s&2==0{1}else{-1},if s&4==0{1}else{-1}]); } let mut o24=t12.clone(); for t in t12.clone(){ o24.push(prim(&qm(&t,&[1,1,0,0]))); }
  let canon=|q:&Q|->Q{ t12.iter().map(|t|prim(&qm(q,t))).min().unwrap() };
  let mut ix:HashMap<Q,usize>=HashMap::new(); let mut fr:Vec<Q>=vec![]; let base=canon(&[1,0,0,0]);
  let mut n=1; while n<=nmax{ let m=n*n; for w in 0..=n{ for x in -n..=n{ let r=m-w*w-x*x; if r<0{continue;} for y in -n..=n{ let r2=r-y*y; if r2<0{continue;} let z=(r2 as f64).sqrt().round() as i64; if z*z!=r2{continue;} for zz in if z==0{vec![0]}else{vec![z,-z]}{ let q=[w,x,y,zz]; if q.iter().fold(0,|g,x|gcd(g,*x))!=1{continue;} let c=canon(&q); if c==base{continue;} if !ix.contains_key(&c){ ix.insert(c,fr.len()); fr.push(c); } } } } } n+=2; }
  let nf=fr.len(); let mut orb=vec![usize::MAX;nf]; let mut reps=vec![]; for i in 0..nf{ if orb[i]!=usize::MAX{continue;} for o in &o24{ let c=canon(&qm(&qm(o,&fr[i]),&qc(o))); orb[ix[&c]]=reps.len(); } reps.push(i); }
  println!("odd part of the denominator <= {}: frames {} (rays {}), orbits under O {}",nmax,nf,12*nf,reps.len());
  let gv=|q:&Q|->[u64;5]{ let r=rot(q); let w=[1,om,om*om%P]; let e=|i:usize,j:usize|{ let mut s=0; for a in 0..3{ s+=w[a]*(r[i][a]*r[j][a]%P)%P; } s%P }; [e(0,0),e(1,1),e(0,1),e(0,2),e(1,2)] };
  // frames sorted by orbit, so that the first label can be taken from the smallest orbit
  let mut ord:Vec<usize>=(0..nf).collect(); ord.sort_by_key(|&i|orb[i]); let g:Vec<[u64;5]>=ord.iter().map(|&i|gv(&fr[i])).collect(); let g0=gv(&base); let start:Vec<usize>={ let mut s=vec![0;reps.len()+1]; for k in 0..reps.len(){ s[k+1]=s[k]+orb.iter().filter(|&&o|o==k).count(); } s };
  let pinv={ let mut x:u64=1; for _ in 0..6{ x=x.wrapping_mul(2u64.wrapping_sub(P.wrapping_mul(x))); } x }; let lim=u64::MAX/P; assert!((7*P).wrapping_mul(pinv)<=lim && (7*P+1).wrapping_mul(pinv)>lim);
  // columns of the 14 x 6 system for every frame and coset type e: label y h^e, cosets m = 1, 2
  let h:Q=[1,1,1,1]; let kq:[Q;4]=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]]; let hp:[Q;3]=[[1,0,0,0],h,[-1,1,1,1]];
  let cos=|q:&Q|->[[u64;15];3]{ let mut o=[[0u64;15];3]; for m in 0..3{ for k in &kq{ let v=rest(&rot(&prim(&qm(&qm(q,&hp[m]),k)))); for i in 0..15{o[m][i]=(o[m][i]+v[i])%P;} } } o };
  let coax=|qs:&[Q]|->bool{ // all frames (with 1) contain a rotation about one common coordinate axis
    (1..4).any(|ax| qs.iter().all(|q| t12.iter().any(|t|{ let z=qm(q,t); (1..4).all(|i|i==ax||z[i]==0) }))) };
  let mut stat:BTreeMap<(&str,bool,bool,usize),u64>=BTreeMap::new(); let mut tested=0u64; let mut open=0u64;
  let mut judge=|kind:&'static str,qs:&[Q],fo:&mut std::io::BufWriter<std::fs::File>|{ let c:Vec<[[u64;15];3]>=qs.iter().map(|q|cos(q)).collect(); let cx=coax(qs); let k=qs.len(); let mut bad=0; for ee in 0..3usize.pow(k as u32){ let mut cols=vec![]; let mut e=vec![]; let mut t=ee; for x in 0..k{ let ex=t%3; t/=3; e.push(ex); for m in 1..3{ cols.push(c[x][(ex+m)%3]); } } let (r,law)=rank14(&cols); *stat.entry((kind,cx,law,2*k-r)).or_insert(0)+=1; if r<2*k{ bad+=1; writeln!(fo,"{} {:?} e {:?} kernel {} law {} coaxial {}",kind,qs,e,2*k-r,law,cx).unwrap(); } } if bad>0&&!cx{open+=1;} };
  for &i in &reps{ judge("single",&[fr[i]],&mut fo); }
  for (oi,&i) in reps.iter().enumerate(){ let gi=gv(&fr[i]); for j in start[oi]..nf{ let qj=fr[ord[j]]; if qj==fr[i]{continue;} let (r,an)=annih(&[g0,gi,g[j]]); if r<3{ judge("pair",&[fr[i],qj],&mut fo); }
      let l=an[0]; let mut hits=vec![]; for k in j+1..nf{ let v=&g[k]; let s=l[0]*v[0]+l[1]*v[1]+l[2]*v[2]+l[3]*v[3]+l[4]*v[4]; if s.wrapping_mul(pinv)<=lim{ hits.push(k); } } tested+=(nf-j-1) as u64;
      for k in hits{ let v=&g[k]; if an[1..].iter().any(|l|(l[0]*v[0]%P+l[1]*v[1]%P+l[2]*v[2]%P+l[3]*v[3]%P+l[4]*v[4]%P)%P!=0){continue;} let qk=fr[ord[k]]; if qk==fr[i]{continue;} judge("triple",&[fr[i],qj,qk],&mut fo); } } }
  println!("frame triples tested {} in {:.0} s",tested,t0.elapsed().as_secs_f64()); println!("(configuration, coaxial about a coordinate axis, law modulo P, dimension of the kernel of the 14 homogeneous rows): number of (frames, coset types)"); for (k,v) in &stat{ println!("  {:?} {}",k,v); } println!("non-coaxial configurations with a kernel modulo P: {}",open); }
