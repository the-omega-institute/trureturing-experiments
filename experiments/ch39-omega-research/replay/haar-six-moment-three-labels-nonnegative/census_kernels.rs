// Reads KER / LAW lines of the census; for every KER triple computes, modulo p, the circuits (pivot columns + one further column) among the T columns and the address columns.
// Distinct circuits (sets of rays modulo inversion) are written once.  usage: census_kernels out_file in_file...
use std::env; use std::fs::File; use std::io::{BufRead,BufReader,Write,BufWriter}; use std::collections::{HashMap,BTreeSet};
const P: u64 = 1073741789;
type Q = [i64; 4];
fn mul(p: Q, q: Q) -> Q { let [a,b,c,d]=p; let [e,f,g,h]=q; [a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e] }
fn conj(p: Q) -> Q { [p[0],-p[1],-p[2],-p[3]] }
fn gcd(a: i64, b: i64) -> i64 { let (mut a, mut b)=(a.abs(),b.abs()); while b!=0 { let t=a%b; a=b; b=t; } a }
fn ray(p: Q) -> Q { let mut g=0; for x in p { g=gcd(g,x); } let mut r=[p[0]/g,p[1]/g,p[2]/g,p[3]/g]; for i in 0..4 { if r[i]!=0 { if r[i]<0 { for j in 0..4 { r[j]=-r[j]; } } break; } } r }
fn canon(q: Q) -> Q { let a=ray(q); let b=ray(conj(q)); if a<b {a} else {b} }
fn nsq(p: Q) -> i64 { p.iter().map(|x| x*x).sum() }
fn powm(mut b: u64, mut e: u64) -> u64 { let mut r=1u64; b%=P; while e>0 { if e&1==1 { r=r*b%P; } b=b*b%P; e>>=1; } r }
fn monos() -> Vec<[usize;4]> { let mut v=vec![]; for a in (0..7).step_by(2) { for b in 0..=(6-a) { for c in 0..=(6-a-b) { v.push([a,b,c,6-a-b-c]); } } } v }
fn monovec(m: &[[usize;4]], q: Q) -> Vec<u64> { let mut pw=[[1u64;7];4]; for i in 0..4 { let b=q[i].rem_euclid(P as i64) as u64; for e in 1..7 { pw[i][e]=pw[i][e-1]*b%P; } } m.iter().map(|e| (pw[0][e[0]]*pw[1][e[1]]%P)*(pw[2][e[2]]*pw[3][e[3]]%P)%P).collect() }
fn ints(s: &str) -> Vec<i64> { let mut v=vec![]; let mut cur=String::new(); for ch in s.chars().chain(" ".chars()) { if ch.is_ascii_digit() || ch=='-' { cur.push(ch); } else if !cur.is_empty() { v.push(cur.parse().unwrap()); cur.clear(); } } v }
fn main() {
    let args: Vec<String>=env::args().collect(); let m=monos(); let old: Vec<Q>={ let mut v=vec![]; for s in [1,-1] { for t in [1,-1] { for u in [1,-1] { v.push([1,s,t,u]); } } } v };
    let tset: BTreeSet<Q>=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]].iter().map(|q| canon(*q)).collect(); assert_eq!(tset.len(),8);
    let mut circ: HashMap<Vec<Q>,u64>=HashMap::new(); let mut nullity: HashMap<usize,u64>=HashMap::new(); let (mut nl,mut mism)=(0u64,0u64);
    for f in &args[2..] { for line in BufReader::new(File::open(f).unwrap()).lines() { let line=line.unwrap(); if !line.starts_with("KER") || !line.contains("rank") { continue; } let tail=line.split("rank").nth(1).unwrap().trim(); if tail.is_empty() { continue; }
        let v=ints(&line[line.find("[[").unwrap()..]); if v.len()!=14 { panic!("bad line {}",line); } let ls: Vec<Q>=(0..3).map(|i| [v[4*i],v[4*i+1],v[4*i+2],v[4*i+3]]).collect(); let (c,r)=(v[12] as usize,v[13] as usize); nl+=1;
        let mut s: BTreeSet<Q>=BTreeSet::new(); for y in &ls { for u in &old { s.insert(canon(mul(*y,conj(*u)))); } } for i in 0..3 { for j in i+1..3 { s.insert(canon(mul(ls[i],conj(ls[j])))); } } for t in &tset { s.remove(t); }
        let mut rays: Vec<Q>=tset.iter().cloned().collect(); rays.extend(s.iter().cloned()); let n=rays.len(); let cols: Vec<Vec<u64>>=rays.iter().map(|q| monovec(&m,*q)).collect();
        // reduced row echelon form of the 50 x n matrix
        let mut a: Vec<Vec<u64>>=(0..50).map(|i| (0..n).map(|j| cols[j][i]).collect()).collect(); let mut piv=vec![]; let mut rk=0;
        for col in 0..n { let mut pv=usize::MAX; for i in rk..50 { if a[i][col]!=0 { pv=i; break; } } if pv==usize::MAX { continue; } a.swap(rk,pv); let iv=powm(a[rk][col],P-2); for j in col..n { a[rk][j]=a[rk][j]*iv%P; } let prow=a[rk].clone();
            for i in 0..50 { if i!=rk { let f=a[i][col]; if f!=0 { let g=P-f; for j in col..n { a[i][j]=(a[i][j]+g*prow[j])%P; } } } } piv.push(col); rk+=1; if rk==50 { break; } }
        if s.len()!=c || rk!=r+8 { mism+=1; } *nullity.entry(n-rk).or_insert(0)+=1;
        for f in 0..n { if piv.contains(&f) { continue; } let mut sup: Vec<Q>=vec![rays[f]]; for (i,p) in piv.iter().enumerate() { if a[i][f]!=0 { sup.push(rays[*p]); } } sup.sort(); *circ.entry(sup).or_insert(0)+=1; } } }
    let mut out=BufWriter::new(File::create(&args[1]).unwrap()); let mut keys: Vec<_>=circ.iter().collect(); keys.sort(); let mut sizes: HashMap<usize,usize>=HashMap::new();
    for (k,c) in &keys { *sizes.entry(k.len()).or_insert(0)+=1; writeln!(out,"{} {:?}",c,k).unwrap(); } let _=nsq([0,0,0,1]);
    let mut nv: Vec<_>=nullity.iter().collect(); nv.sort(); let mut sv: Vec<_>=sizes.iter().collect(); sv.sort(); println!("KER lines {} mismatches {} nullities {:?} distinct circuits {} by size {:?}",nl,mism,nv,keys.len(),sv);
}
