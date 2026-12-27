// Census of triples of added rational unit labels, by right K-classes (K = {1,i,j,k}), for all odd denominators n <= N.
// Exclusion of a triple is rigorous: its different weight columns (weights on T eliminated) and the Haar column are independent modulo P.
// Quick test: the 27 formal columns and the Haar column in 28 random functionals that vanish on T.  Whatever fails it goes to `slow`, where coinciding addresses are merged into one column
// and all 42 functionals are used; so nothing is lost by the projection.
// usage: census N first_orbit last_orbit out_file [slow]     (slow: also the triples with a repeated class or a label in K)
use std::env; use std::fs::File; use std::io::{Write,BufWriter}; use std::collections::{HashMap,BTreeSet}; use std::time::Instant;
const P: u64 = 1073741789; // prime 2^30 - 35
type Q = [i64; 4];
fn mul(p: Q, q: Q) -> Q { let [a,b,c,d]=p; let [e,f,g,h]=q; [a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e] }
fn conj(p: Q) -> Q { [p[0],-p[1],-p[2],-p[3]] }
fn gcd(a: i64, b: i64) -> i64 { let (mut a, mut b)=(a.abs(),b.abs()); while b!=0 { let t=a%b; a=b; b=t; } a }
fn ray(p: Q) -> Q { let mut g=0; for x in p { g=gcd(g,x); } let mut r=[p[0]/g,p[1]/g,p[2]/g,p[3]/g]; for i in 0..4 { if r[i]!=0 { if r[i]<0 { for j in 0..4 { r[j]=-r[j]; } } break; } } r }
fn nsq(p: Q) -> i64 { p.iter().map(|x| x*x).sum() }
#[inline] fn md(x: i64) -> u64 { x.rem_euclid(P as i64) as u64 }
fn powm(mut b: u64, mut e: u64) -> u64 { let mut r=1u64; b%=P; while e>0 { if e&1==1 { r=r*b%P; } b=b*b%P; e>>=1; } r }
fn inv(a: u64) -> u64 { // extended Euclid
    let (mut r0,mut r1)=(P as i64,a as i64); let (mut t0,mut t1)=(0i64,1i64); while r1!=0 { let q=r0/r1; let r=r0-q*r1; r0=r1; r1=r; let t=t0-q*t1; t0=t1; t1=t; } t0.rem_euclid(P as i64) as u64 }
struct Rng(u64); impl Rng { fn next(&mut self) -> u64 { self.0 ^= self.0<<13; self.0 ^= self.0>>7; self.0 ^= self.0<<17; (self.0 >> 20) % P } }
fn monos() -> Vec<[usize;4]> { let mut v=vec![]; for a in (0..7).step_by(2) { for b in 0..=(6-a) { for c in 0..=(6-a-b) { v.push([a,b,c,6-a-b-c]); } } } v }
fn dfact(n: i64) -> u64 { let mut r=1; let mut n=n; while n>1 { r*=n as u64; n-=2; } r }
fn monovec(m: &[[usize;4]], q: Q) -> [u64;50] { // scaled by the integer vector only (a nonzero scalar per column does not matter)
    let mut pw=[[1u64;7];4]; for i in 0..4 { let b=md(q[i]); for e in 1..7 { pw[i][e]=pw[i][e-1]*b%P; } }
    let mut out=[0u64;50]; for k in 0..50 { let e=&m[k]; out[k]=(pw[0][e[0]]*pw[1][e[1]]%P)*(pw[2][e[2]]*pw[3][e[3]]%P)%P; } out }
#[inline] fn dot(a: &[u64], b: &[u64]) -> u64 { let mut s=0u64; let n=a.len().min(b.len()); let mut i=0; while i<n { let e=(i+15).min(n); while i<e { s+=a[i]*b[i]; i+=1; } s%=P; } s }
fn left_null(a: &Vec<Vec<u64>>) -> (usize, Vec<Vec<u64>>) { let r=a.len(); let c=a[0].len(); let mut m: Vec<Vec<u64>>=(0..r).map(|i| { let mut v=a[i].clone(); for j in 0..r { v.push((i==j) as u64); } v }).collect();
    let mut rk=0; for col in 0..c { let mut pv=usize::MAX; for i in rk..r { if m[i][col]!=0 { pv=i; break; } } if pv==usize::MAX { continue; } m.swap(rk,pv); let iv=inv(m[rk][col]); for j in col..c+r { m[rk][j]=m[rk][j]*iv%P; } let prow=m[rk].clone();
        for i in rk+1..r { let f=m[i][col]; if f!=0 { let g=P-f; for j in col..c+r { m[i][j]=(m[i][j]+g*prow[j])%P; } } } rk+=1; if rk==r { break; } } (rk, m[rk..].iter().map(|v| v[c..].to_vec()).collect()) }
fn rank(a: &mut Vec<Vec<u64>>) -> usize { let r=a.len(); if r==0 { return 0; } let c=a[0].len(); let mut rk=0; for col in 0..c { let mut pv=usize::MAX; for i in rk..r { if a[i][col]!=0 { pv=i; break; } } if pv==usize::MAX { continue; } a.swap(rk,pv); let iv=inv(a[rk][col]); for j in col..c { a[rk][j]=a[rk][j]*iv%P; } let prow=a[rk].clone();
        for i in rk+1..r { let f=a[i][col]; if f!=0 { let g=P-f; for j in col..c { a[i][j]=(a[i][j]+g*prow[j])%P; } } } rk+=1; if rk==r { break; } } rk }
fn det3zero(a: &[u64;3], b: &[u64;3], c: &[u64;3]) -> bool { let m=|x: u64,y: u64,z: u64,w: u64| -> u64 { (x*y%P + P - z*w%P)%P }; let d0=m(b[1],c[2],b[2],c[1]); let d1=m(b[2],c[0],b[0],c[2]); let d2=m(b[0],c[1],b[1],c[0]); (a[0]*d0%P+a[1]*d1%P+a[2]*d2%P)%P==0 }
fn main() {
    let args: Vec<String>=env::args().collect(); let nmax: i64=args[1].parse().unwrap(); let lo: usize=args[2].parse().unwrap(); let hi: usize=args[3].parse().unwrap(); let mut out=BufWriter::new(File::create(&args[4]).unwrap()); let do_slow=args.len()>5;
    let t0=Instant::now(); let m=monos(); assert_eq!(m.len(),50);
    let old: Vec<Q>={ let mut v=vec![]; for s in [1,-1] { for t in [1,-1] { for u in [1,-1] { v.push([1,s,t,u]); } } } v };
    let k4: [Q;4]=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]];
    let tcls: Vec<Q>=vec![[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]];
    let evt: Vec<Vec<u64>>=tcls.iter().map(|q| monovec(&m,*q).to_vec()).collect(); let evtt: Vec<Vec<u64>>=(0..50).map(|j| (0..8).map(|i| evt[i][j]).collect()).collect(); let (rt,nul)=left_null(&evtt); assert!(rt==8 && nul.len()==42);
    let mut rng=Rng(88172645463325252); let proj: Vec<Vec<u64>>=(0..28).map(|_| { let co: Vec<u64>=(0..42).map(|_| rng.next()).collect(); (0..50).map(|j| { let mut s=0; for i in 0..42 { s=(s+co[i]*nul[i][j])%P; } s }).collect() }).collect();
    let i192=inv(192); let haar: Vec<u64>=m.iter().map(|e| if e.iter().any(|x| x%2==1) {0} else { e.iter().map(|x| dfact(*x as i64-1)).product::<u64>()%P*i192%P }).collect();
    let hp: Vec<u64>=proj.iter().map(|r| dot(r,&haar)).collect(); let hf: Vec<u64>=nul.iter().map(|r| dot(r,&haar)).collect();
    // classes y K with odd denominator n, 3 <= n <= N
    let cls=|q: Q| -> Q { let mut b=ray(q); for k in &k4 { let r=ray(mul(q,*k)); if r<b { b=r; } } b };
    let mut set: BTreeSet<(i64,Q)>=BTreeSet::new(); let mut cnt: HashMap<i64,usize>=HashMap::new();
    let mut n=3; while n<=nmax { let lim=2*n; let mut c0=0; for a in 0..=lim { for b in -lim..=lim { if a*a+b*b>4*n*n { continue; } for c in -lim..=lim { let s=a*a+b*b+c*c; if s>4*n*n { continue; } for tot in [n*n,4*n*n] { let r=tot-s; if r<0 { continue; } let e=(r as f64).sqrt().round() as i64; if e*e!=r { continue; } for d in [e,-e] { if d==0 && e==0 && d!=e { continue; } let q=[a,b,c,d]; if tot==4*n*n && !(a%2!=0 && b%2!=0 && c%2!=0 && d%2!=0) { continue; } if ray(q)!=q { continue; } if d== -e && e==0 { /* counted once below */ } set.insert((n,cls(q))); } } } } } c0+=set.iter().filter(|x| x.0==n).count(); cnt.insert(n,c0); n+=2; }
    let classes: Vec<(i64,Q)>=set.into_iter().collect(); let nc=classes.len(); let mut idx: HashMap<Q,usize>=HashMap::new(); for (i,q) in classes.iter().enumerate() { idx.insert(q.1,i); }
    let mut kk: Vec<_>=cnt.iter().collect(); kk.sort(); writeln!(out,"N {} classes {} by n {:?}",nmax,nc,kk).unwrap(); println!("N {} classes {} by n {:?}",nmax,nc,kk);
    let mut oct: Vec<Q>=vec![]; for a in -1..=1i64 { for b in -1..=1i64 { for c in -1..=1i64 { for e in -1..=1i64 { let q=[a,b,c,e]; let s=nsq(q); if (s==1||s==2||s==4) && ray(q)==q { oct.push(q); } } } } } assert_eq!(oct.len(),24);
    let mut orb=vec![usize::MAX;nc]; let mut reps=vec![]; for i in 0..nc { if orb[i]!=usize::MAX { continue; } let id=reps.len(); reps.push(i); for o in &oct { let j=*idx.get(&cls(mul(mul(*o,classes[i].1),conj(*o)))).expect("orbit leaves the set"); orb[j]=id; } }
    println!("orbits under O: {}",reps.len()); writeln!(out,"orbits under O: {}",reps.len()).unwrap();
    let ys: Vec<Q>=classes.iter().map(|x| x.1).collect();
    // slow test with repeated addresses removed: (columns, rank of columns, rank with Haar)
    let slow=|ls: &[Q]| -> (usize,usize,usize) { let mut s: BTreeSet<Q>=BTreeSet::new(); let canon=|q: Q| { let a=ray(q); let b=ray(conj(q)); if a<b {a} else {b} };
        for y in ls { for u in &old { s.insert(canon(mul(*y,conj(*u)))); } } for i in 0..ls.len() { for j in i+1..ls.len() { s.insert(canon(mul(ls[i],conj(ls[j])))); } } s.retain(|q| !(nsq(*q)==1 || (nsq(*q)==4 && q.iter().all(|x| x.abs()==1))));
        let vs: Vec<[u64;50]>=s.iter().map(|q| monovec(&m,*q)).collect(); let a: Vec<Vec<u64>>=nul.iter().map(|r| vs.iter().map(|v| dot(r,v)).collect()).collect(); let mut a2: Vec<Vec<u64>>=a.iter().enumerate().map(|(i,r)| { let mut v=r.clone(); v.push(hf[i]); v }).collect(); let mut a1=a; let r1=if vs.is_empty() {0} else {rank(&mut a1)}; (vs.len(),r1,rank(&mut a2)) };
    let g: Q=[4,3,0,0]; let h: Q=[1,1,1,1]; println!("controls (columns, rank, rank with Haar): four labels {:?}, 5,5,13 common axis {:?}, three axes {:?}, three of the four {:?}",slow(&[ray(g),ray(mul(g,h)),ray(conj(g)),ray(mul(conj(g),h))]),slow(&[[4,3,0,0],ray(mul([4,-3,0,0],h)),ray(mul([12,5,0,0],mul(h,h)))]),slow(&[[4,3,0,0],[12,0,5,0],[15,0,0,8]]),slow(&[ray(g),ray(mul(g,h)),ray(conj(g))]));
    let (mut nlaw,mut nker,mut nslow,mut nquick)=(0u64,0u64,0u64,0u64);
    macro_rules! slowcase { ($ls:expr,$tag:expr) => {{ let ls: Vec<Q>=$ls; let (c,r1,r2)=slow(&ls); nslow+=1; if r2==c+1 { false } else if r1==r2 { nlaw+=1; writeln!(out,"LAW {} {:?} columns {} rank {}",$tag,ls,c,r1).unwrap(); true } else { nker+=1; writeln!(out,"KER {} {:?} columns {} rank {}",$tag,ls,c,r1).unwrap(); true } }} }
    if do_slow { // repeated classes and labels in K
        for (oi,&ri) in reps.iter().enumerate() { let g=ys[ri]; let pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];
            slowcase!(vec![g,ray(mul(g,k4[1])),ray(mul(g,k4[2]))],"ggg"); for (a,b) in pairs { slowcase!(vec![k4[a],k4[b],g],"11g"); slowcase!(vec![k4[0],ray(mul(g,k4[a])),ray(mul(g,k4[b]))],"1gg"); }
            for j in 0..nc { if j==ri { continue; } let h=ys[j]; for (a,b) in pairs { slowcase!(vec![ray(mul(g,k4[a])),ray(mul(g,k4[b])),h],"ggh"); }
                if orb[j]>=oi { for a in 0..4 { for b in 0..4 { slowcase!(vec![k4[0],ray(mul(g,k4[a])),ray(mul(h,k4[b]))],"1gh"); } } } } }
        println!("repeated classes and labels in K: tests {} laws {} kernel only {} time {:.0}s",nslow,nlaw,nker,t0.elapsed().as_secs_f64()); writeln!(out,"repeated classes and labels in K: tests {} laws {} kernel only {}",nslow,nlaw,nker).unwrap(); }
    // columns of every class in the 28 random forms, 28 x 8
    let colsp: Vec<Vec<[u64;8]>>=ys.iter().map(|y| { let vs: Vec<[u64;50]>=old.iter().map(|u| monovec(&m,mul(*y,conj(*u)))).collect(); proj.iter().map(|r| { let mut o=[0u64;8]; for k in 0..8 { o[k]=dot(r,&vs[k]); } o }).collect() }).collect();
    let hi=hi.min(reps.len()); let (sl0,ke0)=(nlaw,nker);
    for oi in lo..hi { let gi=reps[oi]; let g=ys[gi]; let list: Vec<usize>=(0..nc).filter(|&j| orb[j]>=oi && j!=gi).collect(); let (l0,k0,s0,q0)=(nlaw,nker,nslow,nquick);
        let a: Vec<Vec<u64>>=(0..28).map(|r| { let mut v=colsp[gi][r].to_vec(); v.push(hp[r]); v }).collect(); let (rk,ng)=left_null(&a); let okg=rk==9; assert!(okg); let n1=19; // 19 rows
        let ngm: Vec<[u64;50]>=ng.iter().map(|r| { let mut o=[0u64;50]; for j in 0..50 { let mut s=0; for i in 0..28 { s=(s+r[i]*proj[i][j])%P; } o[j]=s; } o }).collect();
        // per class: 19 x 12  (8 columns, 4 cross vectors with g)
        let pg: Vec<[[u64;12];19]>=list.iter().map(|&j| { let mut v=[[0u64;12];19]; let cr: Vec<[u64;50]>=k4.iter().map(|k| monovec(&m,mul(mul(g,*k),conj(ys[j])))).collect(); for r in 0..n1 { for k in 0..8 { let mut s=0u64; for i in 0..28 { s+=ng[r][i]*colsp[j][i][k]; if i%14==13 { s%=P; } } v[r][k]=s%P; } for k in 0..4 { v[r][8+k]=dot(&ngm[r],&cr[k]); } } v }).collect();
        for a in 0..list.len() { let hq=ys[list[a]]; let mh: Vec<Vec<u64>>=(0..n1).map(|r| pg[a][r][..8].to_vec()).collect(); let (rk2,nh)=left_null(&mh);
            if rk2==8 { let n2=11; let nhm: Vec<[u64;50]>=nh.iter().map(|r| { let mut o=[0u64;50]; for j in 0..50 { let mut s=0; for i in 0..n1 { s+=r[i]*ngm[i][j]; if i%14==13 { s%=P; } } o[j]=s%P; } o }).collect();
                let mut nha=[[0u64;19];11]; for r in 0..n2 { for i in 0..n1 { nha[r][i]=nh[r][i]; } }
                let gh: Vec<[u64;4]>=(0..n2).map(|r| { let mut o=[0u64;4]; for k in 0..4 { let mut s=0u64; for i in 0..n1 { s+=nha[r][i]*pg[a][i][8+k]; if i%14==13 { s%=P; } } o[k]=s%P; } o }).collect();
                for b in a+1..list.len() { let pb=&pg[b]; let tq=ys[list[b]]; nquick+=16;
                    let mut mm=[[0u64;20];11]; for r in 0..n2 { let mut acc=[0u64;12]; let nr=&nha[r]; for i in 0..14 { let f=nr[i]; let row=&pb[i]; for k in 0..12 { acc[k]+=f*row[k]; } } for k in 0..12 { acc[k]%=P; } for i in 14..19 { let f=nr[i]; let row=&pb[i]; for k in 0..12 { acc[k]+=f*row[k]; } } for k in 0..12 { mm[r][k]=acc[k]%P; } for k in 0..4 { mm[r][12+k]=gh[r][k]; } }
                    // cross vectors h k conj(t)
                    let cr: [[u64;50];4]=[monovec(&m,mul(hq,conj(tq))),monovec(&m,mul(mul(hq,k4[1]),conj(tq))),monovec(&m,mul(mul(hq,k4[2]),conj(tq))),monovec(&m,mul(mul(hq,k4[3]),conj(tq)))]; for r in 0..n2 { for k in 0..4 { mm[r][16+k]=dot(&nhm[r],&cr[k]); } }
                    let mut ok=true; for c in 0..8 { let mut pv=99; for r in c..n2 { if mm[r][c]!=0 { pv=r; break; } } if pv==99 { ok=false; break; } mm.swap(c,pv); let iv=inv(mm[c][c]); let prow=mm[c]; for r in c+1..n2 { let f=mm[r][c]; if f!=0 { let gg=P-f*iv%P; for k in c..20 { mm[r][k]=(mm[r][k]+gg*prow[k])%P; } } } }
                    // cross g k1 conj(t)?  labels: g, h kh, t kt  with rays: g*kh*conj(h) (gh[kh]), g*kt*conj(t) ([8+kt]), h*(kh kt)*conj(t) ([16+khkt])
                    for kh in 0..4 { for kt in 0..4 { let mut bad=!ok; if ok { let c=|k: usize| -> [u64;3] { [mm[8][k],mm[9][k],mm[10][k]] }; bad=det3zero(&c(12+kh),&c(8+kt),&c(16+(kh^kt))); } if bad { slowcase!(vec![g,ray(mul(hq,k4[kh])),ray(mul(tq,k4[kt]))],"ght"); } } } }
            } else { for b in a+1..list.len() { let tq=ys[list[b]]; for kh in 0..4 { for kt in 0..4 { slowcase!(vec![g,ray(mul(hq,k4[kh])),ray(mul(tq,k4[kt]))],"ght"); } } } }
        }
        writeln!(out,"orbit {} rep {:?} n {} quick {} slow {} laws {} kernel-only {} time {:.0}s",oi,g,classes[gi].0,nquick-q0,nslow-s0,nlaw-l0,nker-k0,t0.elapsed().as_secs_f64()).unwrap();out.flush().unwrap(); println!("orbit {} rep {:?} n {} quick {} slow {} laws {} kernel-only {} time {:.0}s",oi,g,classes[gi].0,nquick-q0,nslow-s0,nlaw-l0,nker-k0,t0.elapsed().as_secs_f64());
    }
    writeln!(out,"TOTAL orbits {}..{} quick {} slow {} laws {} (distinct classes {}) kernel-only {} (distinct classes {})",lo,hi,nquick,nslow,nlaw,nlaw-sl0,nker,nker-ke0).unwrap(); println!("TOTAL orbits {}..{} quick {} slow {} laws {} (distinct classes {}) kernel-only {} (distinct classes {})",lo,hi,nquick,nslow,nlaw,nlaw-sl0,nker,nker-ke0);
}
