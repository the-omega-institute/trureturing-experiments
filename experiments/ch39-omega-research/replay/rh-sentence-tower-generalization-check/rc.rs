// 另写的类型检查器，只用标准库。与 kernel.py 没有共用代码，作者也不同。
// 读入 export.py 写出的声明，从头核对：类型推断、归纳类型（宇宙、严格正性、Lean 的大消去判据）、递归子类型与归约规则都在这里计算。
// 规则：beta、delta、iota、函数 eta、定义的证明无关性（可关）。可选：K 式归约、展开定理。没有公理、没有结构 eta、没有宇宙累积。
// 两种比较次序：own（朴素）；lean（照记忆中 Lean 4 的 C++ 内核 type_checker.cpp 的步骤次序写，没有核对源码）。
use std::collections::{HashMap, HashSet, BTreeMap, BTreeSet};
use std::fmt::Write as _;
type T = u32;
const NONE: u32 = u32::MAX;
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
enum K { Var(u32), Fv(u32), Sort(u32), Const(u32), App(T, T), Lam(T, T), Pi(T, T) }
use K::*;
type R<X> = Result<X, String>;
#[derive(Clone)]
enum Info {
    Undef,
    Ax { ty: T },
    Def { ty: T, val: T, h: u32 },
    Thm { ty: T, val: T },
    Ind { ty: T, np: usize, nidx: usize, ctors: Vec<u32>, sort: u32, large: bool, klike: bool, rec: bool },
    Ctor { ty: T, ind: u32, np: usize, nf: usize },
    Rec { ty: T, ind: u32, np: usize, nm: usize, nidx: usize, rules: Vec<(u32, usize, T)>, v: u32 },
}
#[derive(Clone, Copy)]
struct Opt { pi: bool, thm: bool, k: bool, lean: bool }
#[derive(Default, Clone)]
struct Stat { pi: u64, k: u64, eta: u64, thm: u64, defeq: u64 }
struct Ck {
    n: Vec<K>, tab: HashMap<K, T>, lb: Vec<u32>, hf: Vec<bool>, fvty: Vec<T>,
    info: Vec<Info>, names: Vec<String>,
    inf: Vec<T>, inf0: Vec<T>, wc: Vec<T>, wh: Vec<T>,
    eqt: HashSet<(T, T)>, eqf: HashSet<(T, T)>, fail: HashSet<(T, T)>,
    o: Opt, st: Stat, fuel: u64, notes: Vec<String>,
}
impl Ck {
    fn new(o: Opt) -> Ck {
        Ck { n: vec![], tab: HashMap::new(), lb: vec![], hf: vec![], fvty: vec![], info: vec![], names: vec![], inf: vec![], inf0: vec![], wc: vec![], wh: vec![],
             eqt: HashSet::new(), eqf: HashSet::new(), fail: HashSet::new(), o, st: Stat::default(), fuel: u64::MAX, notes: vec![] }
    }
    fn mk(&mut self, k: K) -> T {
        if let Some(&t) = self.tab.get(&k) { return t; }
        let (l, f) = match k {
            Var(i) => (i + 1, false), Fv(_) => (0, true), Sort(_) | Const(_) => (0, false),
            App(a, b) => (self.lb[a as usize].max(self.lb[b as usize]), self.hf[a as usize] || self.hf[b as usize]),
            Lam(a, b) | Pi(a, b) => (self.lb[a as usize].max(self.lb[b as usize].saturating_sub(1)), self.hf[a as usize] || self.hf[b as usize]),
        };
        let t = self.n.len() as T;
        self.n.push(k); self.tab.insert(k, t); self.lb.push(l); self.hf.push(f);
        self.inf.push(NONE); self.inf0.push(NONE); self.wc.push(NONE); self.wh.push(NONE); t
    }
    fn at(&self, t: T) -> K { self.n[t as usize] }
    fn app(&mut self, f: T, xs: &[T]) -> T { let mut r = f; for &x in xs { r = self.mk(App(r, x)); } r }
    fn spine(&self, t: T) -> (T, Vec<T>) {
        let mut xs = vec![]; let mut t = t;
        while let App(f, x) = self.at(t) { xs.push(x); t = f; }
        xs.reverse(); (t, xs)
    }
    fn head(&self, t: T) -> T { let mut t = t; while let App(f, _) = self.at(t) { t = f; } t }
    fn fresh(&mut self, ty: T) -> T { let i = self.fvty.len() as u32; self.fvty.push(ty); self.mk(Fv(i)) }
    // Var(d) 换成 xs 的最后一个，Var(d+1) 换成倒数第二个……；xs 都没有松散变元
    fn inst(&mut self, t: T, xs: &[T]) -> T { let mut m = HashMap::new(); self.inst_(t, 0, xs, &mut m) }
    fn inst_(&mut self, t: T, d: u32, xs: &[T], m: &mut HashMap<(T, u32), T>) -> T {
        if self.lb[t as usize] <= d { return t; }
        if let Some(&r) = m.get(&(t, d)) { return r; }
        let n = xs.len() as u32;
        let r = match self.at(t) {
            Var(i) => if i - d < n { xs[(n - 1 - (i - d)) as usize] } else { self.mk(Var(i - n)) },
            App(a, b) => { let a = self.inst_(a, d, xs, m); let b = self.inst_(b, d, xs, m); self.mk(App(a, b)) }
            Lam(a, b) => { let a = self.inst_(a, d, xs, m); let b = self.inst_(b, d + 1, xs, m); self.mk(Lam(a, b)) }
            Pi(a, b) => { let a = self.inst_(a, d, xs, m); let b = self.inst_(b, d + 1, xs, m); self.mk(Pi(a, b)) }
            _ => unreachable!(),
        };
        m.insert((t, d), r); r
    }
    // 把自由变元 xs 换成绑定变元，xs 的最后一个成为 Var(0)
    fn abst(&mut self, t: T, xs: &[T]) -> T {
        let mp: HashMap<T, u32> = xs.iter().rev().enumerate().map(|(i, &x)| (x, i as u32)).collect();
        let mut m = HashMap::new(); self.abst_(t, 0, &mp, &mut m)
    }
    fn abst_(&mut self, t: T, d: u32, mp: &HashMap<T, u32>, m: &mut HashMap<(T, u32), T>) -> T {
        if !self.hf[t as usize] { return t; }
        if let Some(&r) = m.get(&(t, d)) { return r; }
        let r = match self.at(t) {
            Fv(_) => if let Some(&i) = mp.get(&t) { self.mk(Var(i + d)) } else { t },
            App(a, b) => { let a = self.abst_(a, d, mp, m); let b = self.abst_(b, d, mp, m); self.mk(App(a, b)) }
            Lam(a, b) => { let a = self.abst_(a, d, mp, m); let b = self.abst_(b, d + 1, mp, m); self.mk(Lam(a, b)) }
            Pi(a, b) => { let a = self.abst_(a, d, mp, m); let b = self.abst_(b, d + 1, mp, m); self.mk(Pi(a, b)) }
            _ => t,
        };
        m.insert((t, d), r); r
    }
    fn bind(&mut self, lam: bool, xs: &[T], body: T) -> T {
        let mut r = self.abst(body, xs);
        for i in (0..xs.len()).rev() {
            let ty = if let Fv(k) = self.at(xs[i]) { self.fvty[k as usize] } else { unreachable!() };
            let ty = self.abst(ty, &xs[..i]);
            r = if lam { self.mk(Lam(ty, r)) } else { self.mk(Pi(ty, r)) };
        }
        r
    }
    // ---- 归约 ----
    fn whnf_core(&mut self, e: T) -> T {
        if !matches!(self.at(e), App(..)) { return e; }
        if self.wc[e as usize] != NONE { return self.wc[e as usize]; }
        let (h, xs) = self.spine(e);
        let r = if let Lam(..) = self.at(h) {
            let mut b = h; let mut k = 0;
            while let Lam(_, c) = self.at(b) { if k == xs.len() { break; } b = c; k += 1; }
            let b = self.inst(b, &xs[..k]); let t = self.app(b, &xs[k..]); self.whnf_core(t)
        } else if let Const(c) = self.at(h) {
            if let Some(t) = self.iota(c, &xs) { self.whnf_core(t) } else { e }
        } else { e };
        self.wc[e as usize] = r; r
    }
    fn iota(&mut self, c: u32, xs: &[T]) -> Option<T> {
        let (ind, np, nm, nidx, _v) = match &self.info[c as usize] { Info::Rec { ind, np, nm, nidx, v, .. } => (*ind, *np, *nm, *nidx, *v), _ => return None };
        let mj = np + 1 + nm + nidx;
        if xs.len() <= mj { return None; }
        let mut major = xs[mj];
        if self.o.k { if let Some(m) = self.to_ctor_k(ind, major) { if m != major { self.st.k += 1; } major = m; } }
        let major = self.whnf(major);
        let (h, ca) = self.spine(major);
        let cc = if let Const(k) = self.at(h) { k } else { return None };
        let (nf, rhs) = match &self.info[c as usize] { Info::Rec { rules, .. } => { let r = rules.iter().find(|r| r.0 == cc)?; (r.1, r.2) } _ => unreachable!() };
        if ca.len() != np + nf { return None; }
        let t = self.app(rhs, &xs[..np + 1 + nm]); let t = self.app(t, &ca[np..]);
        Some(self.app(t, &xs[mj + 1..]))
    }
    // K 式归约（Lean 有，kernel.py 没有）：Prop 中只有一个无字段构造子的归纳类型，主前提的类型与构造子的类型定义相等时换成构造子
    fn to_ctor_k(&mut self, ind: u32, major: T) -> Option<T> {
        let (np, ct) = match &self.info[ind as usize] { Info::Ind { klike: true, np, ctors, .. } => (*np, ctors[0]), _ => return None };
        let ty = self.infer0(major).ok()?; let ty = self.whnf(ty);
        let (h, xs) = self.spine(ty);
        if self.at(h) != Const(ind) { return None; }
        let c = self.mk(Const(ct)); let m = self.app(c, &xs[..np]);
        let t2 = self.infer0(m).ok()?;
        if self.defeq(ty, t2).ok()? { Some(m) } else { None }
    }
    fn unfold(&mut self, e: T) -> Option<T> {
        let (h, xs) = self.spine(e);
        let v = match self.at(h) { Const(c) => match &self.info[c as usize] {
            Info::Def { val, .. } => *val,
            Info::Thm { val, .. } if self.o.thm => { let v = *val; self.st.thm += 1; v }
            _ => return None }, _ => return None };
        Some(self.app(v, &xs))
    }
    fn whnf(&mut self, e: T) -> T {
        if self.wh[e as usize] != NONE { return self.wh[e as usize]; }
        let mut r = e;
        loop { r = self.whnf_core(r); match self.unfold(r) { Some(u) => r = u, None => break } }
        self.wh[e as usize] = r; self.wh[r as usize] = r; r
    }
    // Lean 的高度：定义为 1 + 所含定义的最大高度；定理当作最低优先级
    fn delta_h(&self, e: T) -> Option<u32> {
        match self.at(self.head(e)) { Const(c) => match &self.info[c as usize] { Info::Def { h, .. } => Some(*h + 1), Info::Thm { .. } if self.o.thm => Some(0), _ => None }, _ => None }
    }
    // ---- 类型推断 ----
    fn cty(&self, c: u32) -> R<T> {
        match &self.info[c as usize] { Info::Undef => Err(format!("常量还没有声明：{}", self.names[c as usize])),
            Info::Ax { ty } | Info::Def { ty, .. } | Info::Thm { ty, .. } | Info::Ind { ty, .. } | Info::Ctor { ty, .. } | Info::Rec { ty, .. } => Ok(*ty) }
    }
    fn sort_of(&mut self, ty: T) -> R<u32> {
        let s = self.infer(ty)?; let s = self.whnf(s);
        if let Sort(n) = self.at(s) { Ok(n) } else { Err(format!("不是类型：{}", self.show(ty))) }
    }
    fn infer(&mut self, t: T) -> R<T> {          // 全部检查
        if self.inf[t as usize] != NONE { return Ok(self.inf[t as usize]); }
        if self.lb[t as usize] > 0 { return Err("松散变元".into()); }
        let r = match self.at(t) {
            Var(_) => unreachable!(), Fv(i) => self.fvty[i as usize], Sort(n) => self.mk(Sort(n + 1)), Const(c) => self.cty(c)?,
            App(f, x) => {
                let ft = self.infer(f)?; let ft = self.whnf(ft);
                let (d, c) = if let Pi(d, c) = self.at(ft) { (d, c) } else { return Err(format!("不是函数：{}", self.show(f))) };
                let xt = self.infer(x)?;
                if !self.defeq(xt, d)? { return Err(format!("自变量类型不符\n    项 {}\n    有 {}\n    要 {}", self.show(x), self.show(xt), self.show(d))); }
                self.inst(c, &[x])
            }
            Lam(a, b) => { self.sort_of(a)?; let x = self.fresh(a); let b = self.inst(b, &[x]); let bt = self.infer(b)?; self.bind(false, &[x], bt) }
            Pi(a, b) => {
                let s1 = self.sort_of(a)?; let x = self.fresh(a); let b = self.inst(b, &[x]); let s2 = self.sort_of(b)?;
                self.mk(Sort(if s2 == 0 { 0 } else { s1.max(s2) }))
            }
        };
        self.inf[t as usize] = r; Ok(r)
    }
    fn infer0(&mut self, t: T) -> R<T> {         // 只推断，不检查（用在比较过程里；项已经是良类型的）
        if self.inf[t as usize] != NONE { return Ok(self.inf[t as usize]); }
        if self.inf0[t as usize] != NONE { return Ok(self.inf0[t as usize]); }
        let r = match self.at(t) {
            App(..) => {
                let (h, xs) = self.spine(t); let mut ft = self.infer0(h)?; let mut j = 0;
                for i in 0..xs.len() {
                    if let Pi(_, c) = self.at(ft) { ft = c; } else {
                        let f1 = self.inst(ft, &xs[j..i]); let f1 = self.whnf(f1);
                        if let Pi(_, c) = self.at(f1) { ft = c; j = i; } else { return Err("infer0：不是函数".into()) }
                    }
                }
                self.inst(ft, &xs[j..])
            }
            Lam(a, b) => { let x = self.fresh(a); let b = self.inst(b, &[x]); let bt = self.infer0(b)?; self.bind(false, &[x], bt) }
            Pi(a, b) => {
                let s1 = self.infer0(a)?; let s1 = self.whnf(s1); let x = self.fresh(a); let b = self.inst(b, &[x]); let s2 = self.infer0(b)?; let s2 = self.whnf(s2);
                match (self.at(s1), self.at(s2)) { (Sort(a), Sort(b)) => self.mk(Sort(if b == 0 { 0 } else { a.max(b) })), _ => return Err("infer0：不是类型".into()) }
            }
            _ => return self.infer(t),
        };
        self.inf0[t as usize] = r; Ok(r)
    }
    fn is_prop(&mut self, ty: T) -> R<bool> { let s = self.infer0(ty)?; let s = self.whnf(s); Ok(self.at(s) == Sort(0)) }
    // ---- 定义等式 ----
    fn defeq(&mut self, a: T, b: T) -> R<bool> {
        if a == b { return Ok(true); }
        let k = if a < b { (a, b) } else { (b, a) };
        if self.eqt.contains(&k) { return Ok(true); }
        if self.eqf.contains(&k) { return Ok(false); }
        if self.fuel == 0 { return Err("超出步数上限".into()); }
        self.fuel -= 1; self.st.defeq += 1;
        let r = if self.o.lean { self.deq_lean(a, b)? } else { self.deq_own(a, b)? };
        if r { self.eqt.insert(k); } else { self.eqf.insert(k); }
        Ok(r)
    }
    fn binder(&mut self, a: T, a2: T, b: T, b2: T) -> R<bool> {
        if !self.defeq(a, b)? { return Ok(false); }
        if self.lb[a2 as usize] == 0 && self.lb[b2 as usize] == 0 { return self.defeq(a2, b2); }
        let x = self.fresh(a); let u = self.inst(a2, &[x]); let v = self.inst(b2, &[x]); self.defeq(u, v)
    }
    fn args(&mut self, xs: &[T], ys: &[T]) -> R<bool> {
        if xs.len() != ys.len() { return Ok(false); }
        for i in 0..xs.len() { if !self.defeq(xs[i], ys[i])? { return Ok(false); } }
        Ok(true)
    }
    fn deq_own(&mut self, a: T, b: T) -> R<bool> {
        let mut a = self.whnf_core(a); let mut b = self.whnf_core(b);
        if a == b { return Ok(true); }
        // 证明无关性：两边都是证明，且所证命题定义相等
        if self.o.pi && !matches!(self.at(a), Sort(_) | Pi(..)) && !matches!(self.at(b), Sort(_) | Pi(..)) {
            let ta = self.infer0(a)?;
            if self.is_prop(ta)? { let tb = self.infer0(b)?; if self.defeq(ta, tb)? { self.st.pi += 1; return Ok(true); } }
        }
        loop {
            match (self.at(a), self.at(b)) {
                (Sort(m), Sort(n)) => return Ok(m == n),
                (Lam(p, q), Lam(r, s)) | (Pi(p, q), Pi(r, s)) => return self.binder(p, q, r, s),
                _ => {}
            }
            let (da, db) = (self.delta_h(a), self.delta_h(b));
            if da.is_none() && db.is_none() { break; }
            let (ha, xs) = self.spine(a); let (hb, ys) = self.spine(b);
            if ha == hb && self.args(&xs, &ys)? { return Ok(true); }
            if da >= db { let u = self.unfold(a).unwrap(); a = self.whnf_core(u); }
            if db >= da { let u = self.unfold(b).unwrap(); b = self.whnf_core(u); }
            if a == b { return Ok(true); }
        }
        match (self.at(a), self.at(b)) {
            (Lam(d, c), _) => { let x = self.fresh(d); let u = self.inst(c, &[x]); let v = self.mk(App(b, x)); let r = self.defeq(u, v)?; if r { self.st.eta += 1; } return Ok(r); }
            (_, Lam(d, c)) => { let x = self.fresh(d); let u = self.inst(c, &[x]); let v = self.mk(App(a, x)); let r = self.defeq(u, v)?; if r { self.st.eta += 1; } return Ok(r); }
            _ => {}
        }
        let (ha, xs) = self.spine(a); let (hb, ys) = self.spine(b);
        if xs.is_empty() || ys.is_empty() { return Ok(false); }   // a != b
        if ha != hb { return Ok(false); }
        self.args(&xs, &ys)
    }
    fn quick(&mut self, a: T, b: T) -> R<Option<bool>> {
        if a == b { return Ok(Some(true)); }
        let k = if a < b { (a, b) } else { (b, a) };
        if self.eqt.contains(&k) { return Ok(Some(true)); }
        Ok(match (self.at(a), self.at(b)) {
            (Sort(m), Sort(n)) => Some(m == n),
            (Lam(p, q), Lam(r, s)) | (Pi(p, q), Pi(r, s)) => Some(self.binder(p, q, r, s)?),
            _ => None })
    }
    fn deq_lean(&mut self, a: T, b: T) -> R<bool> {   // 次序照 is_def_eq_core（只凭记忆）；没有 Nat 字面量、结构 eta、unit-like
        if let Some(r) = self.quick(a, b)? { return Ok(r); }
        let mut t = self.whnf_core(a); let mut s = self.whnf_core(b);
        if t != a || s != b { if let Some(r) = self.quick(t, s)? { return Ok(r); } }
        if self.o.pi {
            let tt = self.infer0(t)?;
            if self.is_prop(tt)? { let ts = self.infer0(s)?; let r = self.defeq(tt, ts)?; if r { self.st.pi += 1; } return Ok(r); }
        }
        loop {                                   // lazy_delta_reduction
            let (dt, ds) = (self.delta_h(t), self.delta_h(s));
            match (dt, ds) {
                (None, None) => break,
                (Some(_), None) => { let u = self.unfold(t).unwrap(); t = self.whnf_core(u); }
                (None, Some(_)) => { let u = self.unfold(s).unwrap(); s = self.whnf_core(u); }
                (Some(x), Some(y)) if x < y => { let u = self.unfold(s).unwrap(); s = self.whnf_core(u); }
                (Some(x), Some(y)) if x > y => { let u = self.unfold(t).unwrap(); t = self.whnf_core(u); }
                (Some(x), Some(_)) => {
                    let (ht, xs) = self.spine(t); let (hs, ys) = self.spine(s);
                    if ht == hs && !xs.is_empty() && !ys.is_empty() && x > 0 && !self.fail.contains(&(t, s)) {
                        if self.args(&xs, &ys)? { return Ok(true); }
                        self.fail.insert((t, s));
                    }
                    let u = self.unfold(t).unwrap(); t = self.whnf_core(u); let u = self.unfold(s).unwrap(); s = self.whnf_core(u);
                }
            }
            if let Some(r) = self.quick(t, s)? { return Ok(r); }
        }
        if t == s { return Ok(true); }
        let (ht, xs) = self.spine(t); let (hs, ys) = self.spine(s);
        if !xs.is_empty() && xs.len() == ys.len() && self.defeq(ht, hs)? && self.args(&xs, &ys)? { return Ok(true); }
        for (l, r) in [(t, s), (s, t)] {
            if matches!(self.at(l), Lam(..)) && !matches!(self.at(r), Lam(..)) {
                let rt = self.infer0(r)?; let rt = self.whnf(rt);
                if let Pi(d, _) = self.at(rt) { let v0 = self.mk(Var(0)); let bd = self.mk(App(r, v0)); let n = self.mk(Lam(d, bd));
                    if self.defeq(l, n)? { self.st.eta += 1; return Ok(true); } }
            }
        }
        Ok(false)
    }
    // ---- 声明 ----
    fn height(&self, t: T) -> u32 {
        let mut seen = HashSet::new(); let mut st = vec![t]; let mut m = 0;
        while let Some(u) = st.pop() {
            if !seen.insert(u) { continue; }
            match self.at(u) { Const(c) => if let Info::Def { h, .. } = &self.info[c as usize] { m = m.max(*h) },
                App(a, b) | Lam(a, b) | Pi(a, b) => { st.push(a); st.push(b); } _ => {} }
        }
        m
    }
    fn closed(&self, t: T) -> R<()> { if self.lb[t as usize] > 0 || self.hf[t as usize] { Err("项不闭".into()) } else { Ok(()) } }
    fn undef(&self, c: u32) -> R<()> { if let Info::Undef = self.info[c as usize] { Ok(()) } else { Err(format!("重复声明 {}", self.names[c as usize])) } }
    fn add_ax(&mut self, c: u32, ty: T) -> R<()> { self.undef(c)?; self.closed(ty)?; self.sort_of(ty)?; self.info[c as usize] = Info::Ax { ty }; Ok(()) }
    fn add_def(&mut self, c: u32, ty: T, val: T, thm: bool) -> R<()> {
        self.undef(c)?; self.closed(ty)?; self.closed(val)?;
        let s = self.sort_of(ty)?;
        if thm && s != 0 { return Err("定理的类型不是命题".into()); }
        let vt = self.infer(val)?;
        if !self.defeq(vt, ty)? { return Err(format!("类型不符\n    有 {}\n    要 {}", self.show(vt), self.show(ty))); }
        let h = 1 + self.height(val);
        self.info[c as usize] = if thm { Info::Thm { ty, val } } else { Info::Def { ty, val, h } }; Ok(())
    }
    fn occurs(&self, t: T, c: u32) -> bool {
        let mut seen = HashSet::new(); let mut st = vec![t];
        while let Some(u) = st.pop() {
            if !seen.insert(u) { continue; }
            match self.at(u) { Const(k) => if k == c { return true; }, App(a, b) | Lam(a, b) | Pi(a, b) => { st.push(a); st.push(b); } _ => {} }
        }
        false
    }
    fn tele(&mut self, t: T, max: usize) -> (Vec<T>, T) {
        let mut xs = vec![]; let mut t = t;
        while xs.len() < max {
            if !matches!(self.at(t), Pi(..)) { t = self.whnf(t); }
            if let Pi(d, c) = self.at(t) { let x = self.fresh(d); xs.push(x); t = self.inst(c, &[x]); } else { break; }
        }
        (xs, t)
    }
    fn ty_of_fv(&self, x: T) -> T { if let Fv(i) = self.at(x) { self.fvty[i as usize] } else { unreachable!() } }
    // 有效的归纳应用 I ps idx，idx 中不含 I；返回 idx
    fn valid_app(&self, t: T, ind: u32, ps: &[T], nidx: usize) -> Option<Vec<T>> {
        let (h, xs) = self.spine(t);
        if self.at(h) != Const(ind) || xs.len() != ps.len() + nidx || xs[..ps.len()] != *ps { return None; }
        if xs[ps.len()..].iter().any(|&u| self.occurs(u, ind)) { return None; }
        Some(xs[ps.len()..].to_vec())
    }
    // 字段类型：Some((ys, idx)) 为递归字段 Pi ys, I ps idx；None 为非递归；严格正性不成立则报错。先算 whnf 再看，所以藏在定义后面也看得见
    fn field(&mut self, ty: T, ind: u32, ps: &[T], nidx: usize) -> R<Option<(Vec<T>, Vec<T>)>> {
        let mut ys = vec![]; let mut t = self.whnf(ty);
        if !self.occurs(t, ind) && !self.occurs_deep(ty, ind) { return Ok(None); }
        loop {
            t = self.whnf(t);
            if !self.occurs(t, ind) { return if ys.is_empty() { Ok(None) } else { Err("归纳类型只出现在箭头左边".into()) }; }
            if let Pi(d, c) = self.at(t) {
                if self.occurs(d, ind) || self.occurs_deep(d, ind) { return Err("非严格正".into()); }
                let x = self.fresh(d); ys.push(x); t = self.inst(c, &[x]); continue;
            }
            return match self.valid_app(t, ind, ps, nidx) { Some(ix) => Ok(Some((ys, ix))), None => Err("归纳类型的出现方式不合法（嵌套或参数改变）".into()) };
        }
    }
    // 出现在所引用定义的展开里也算出现
    fn occurs_deep(&self, t: T, c: u32) -> bool {
        let mut seen = HashSet::new(); let mut st = vec![t];
        while let Some(u) = st.pop() {
            if !seen.insert(u) { continue; }
            match self.at(u) { Const(k) => { if k == c { return true; } if let Info::Def { val, .. } = &self.info[k as usize] { st.push(*val); } }
                App(a, b) | Lam(a, b) | Pi(a, b) => { st.push(a); st.push(b); } _ => {} }
        }
        false
    }
    fn add_ind(&mut self, c: u32, np: usize, ty: T, ctors: &[(u32, T)]) -> R<()> {
        self.undef(c)?; self.closed(ty)?; self.sort_of(ty)?;
        let (ps, r) = self.tele(ty, np); if ps.len() != np { return Err("参数个数".into()); }
        let (ix, s) = self.tele(r, usize::MAX); let s = self.whnf(s);
        let s = if let Sort(s) = self.at(s) { s } else { return Err("归纳类型的类型不以 Sort 结尾".into()) };
        let nidx = ix.len();
        self.info[c as usize] = Info::Ind { ty, np, nidx, ctors: ctors.iter().map(|x| x.0).collect(), sort: s, large: false, klike: false, rec: false };
        let mut large = s != 0 || ctors.len() <= 1; let mut klike = s == 0 && ctors.len() == 1; let mut isrec = false;
        let mut res = vec![];
        for &(cn, ct) in ctors {
            self.undef(cn)?; self.closed(ct)?; self.sort_of(ct)?;
            let mut t = ct;
            for &p in &ps {
                t = self.whnf(t);
                if let Pi(d, b) = self.at(t) { let pt = self.ty_of_fv(p); if !self.defeq(d, pt)? { return Err("构造子的参数类型不符".into()); } t = self.inst(b, &[p]); }
                else { return Err("构造子缺参数".into()); }
            }
            let (xs, r) = self.tele(t, usize::MAX);
            let ri = match self.valid_app(r, c, &ps, nidx) { Some(i) => i, None => return Err(format!("构造子 {} 的结果类型不合法", self.names[cn as usize])) };
            for &x in &xs {
                let xt = self.ty_of_fv(x); let fs = self.sort_of(xt)?;
                if s != 0 && fs > s { return Err(format!("构造子 {} 的字段宇宙过大（{} > {}）", self.names[cn as usize], fs, s)); }
                if self.field(xt, c, &ps, nidx)?.is_some() { isrec = true; }
                // Lean 的大消去判据：Prop 中恰一个构造子时，每个不是证明的字段都要作为结果类型的自变量出现
                if s == 0 && fs != 0 && !ri.contains(&x) { large = false; }
            }
            if !xs.is_empty() { klike = false; }
            res.push(xs.len());
        }
        if s == 0 && ctors.len() > 1 { large = false; }
        for (i, &(cn, ct)) in ctors.iter().enumerate() { self.info[cn as usize] = Info::Ctor { ty: ct, ind: c, np, nf: res[i] }; }
        self.info[c as usize] = Info::Ind { ty, np, nidx, ctors: ctors.iter().map(|x| x.0).collect(), sort: s, large, klike, rec: isrec };
        Ok(())
    }
    fn add_rec(&mut self, c: u32, ind: u32, v: u32) -> R<()> {
        self.undef(c)?;
        let (ity, np, nidx, ctors, large) = match &self.info[ind as usize] { Info::Ind { ty, np, nidx, ctors, large, .. } => (*ty, *np, *nidx, ctors.clone(), *large), _ => return Err("不是归纳类型".into()) };
        if v != 0 && !large { return Err(format!("不允许大消去：{}", self.names[ind as usize])); }
        let (ps, r) = self.tele(ity, np); let (ix, _) = self.tele(r, usize::MAX);
        let ic = self.mk(Const(ind)); let ip = self.app(ic, &ps); let maj_t = self.app(ip, &ix); let maj = self.fresh(maj_t);
        let sv = self.mk(Sort(v)); let mut bs = ix.clone(); bs.push(maj); let mt = self.bind(false, &bs, sv); let mot = self.fresh(mt);
        let mut minors = vec![]; let mut data = vec![];
        for &cn in &ctors {
            let ct = self.cty(cn)?; let mut t = ct;
            for &p in &ps { t = self.whnf(t); if let Pi(_, b) = self.at(t) { t = self.inst(b, &[p]); } else { return Err("add_rec".into()); } }
            let (xs, r) = self.tele(t, usize::MAX); let (_, ra) = self.spine(r);
            let mut ihs = vec![]; let mut recs = vec![];
            for &x in &xs {
                let xt = self.ty_of_fv(x);
                if let Some((ys, idx)) = self.field(xt, ind, &ps, nidx)? {
                    let fy = self.app(x, &ys); let m = self.app(mot, &idx); let m = self.mk(App(m, fy)); let ht = self.bind(false, &ys, m);
                    ihs.push(self.fresh(ht)); recs.push((x, ys, idx));
                }
            }
            let cc = self.mk(Const(cn)); let cv = self.app(cc, &ps); let cv = self.app(cv, &xs);
            let m = self.app(mot, &ra[np..]); let m = self.mk(App(m, cv));
            let mut bs = xs.clone(); bs.extend(&ihs); let mt = self.bind(false, &bs, m);
            minors.push(self.fresh(mt)); data.push((cn, xs, recs));
        }
        let mut bs = ps.clone(); bs.push(mot); bs.extend(&minors); bs.extend(&ix); bs.push(maj);
        let b = self.app(mot, &ix); let b = self.mk(App(b, maj)); let ty = self.bind(false, &bs, b);
        let rc = self.mk(Const(c)); let mut pre = ps.clone(); pre.push(mot); pre.extend(&minors);
        let mut rules = vec![];
        for (j, (cn, xs, recs)) in data.into_iter().enumerate() {
            let mut args = xs.clone();
            for (x, ys, idx) in recs { let r = self.app(rc, &pre); let r = self.app(r, &idx); let fy = self.app(x, &ys); let r = self.mk(App(r, fy)); args.push(self.bind(true, &ys, r)); }
            let b = self.app(minors[j], &args); let mut bs = pre.clone(); bs.extend(&xs); let rhs = self.bind(true, &bs, b);
            rules.push((cn, xs.len(), rhs));
        }
        self.info[c as usize] = Info::Rec { ty, ind, np, nm: ctors.len(), nidx, rules: rules.clone(), v };
        self.sort_of(ty)?;
        for (_, _, rhs) in rules { self.infer(rhs)?; }   // 规则右端良类型
        Ok(())
    }
    // ---- 打印 ----
    fn show(&self, t: T) -> String { let mut s = String::new(); self.pr(t, &mut vec![], &mut s, 0, 14); s }
    fn show_full(&self, t: T) -> String { let mut s = String::new(); self.pr(t, &mut vec![], &mut s, 0, 400); s }
    fn pr(&self, t: T, cx: &mut Vec<String>, s: &mut String, p: u8, d: u32) {
        if d == 0 { s.push('…'); return; }
        match self.at(t) {
            Var(i) => { let n = cx.len(); if (i as usize) < n { s.push_str(&cx[n - 1 - i as usize]) } else { let _ = write!(s, "#{}", i); } }
            Fv(i) => { let _ = write!(s, "x{}", i); }
            Sort(0) => s.push_str("Prop"), Sort(1) => s.push_str("Type"), Sort(n) => { let _ = write!(s, "Type{}", n - 1); }
            Const(c) => s.push_str(&self.names[c as usize]),
            App(..) => { let (h, xs) = self.spine(t); if p > 1 { s.push('('); } self.pr(h, cx, s, 2, d - 1); for x in xs { s.push(' '); self.pr(x, cx, s, 2, d - 1); } if p > 1 { s.push(')'); } }
            Lam(a, b) => { if p > 0 { s.push('('); } let n = format!("v{}", cx.len()); let _ = write!(s, "fun {} : ", n); self.pr(a, cx, s, 1, d - 1); s.push_str(" => "); cx.push(n); self.pr(b, cx, s, 0, d - 1); cx.pop(); if p > 0 { s.push(')'); } }
            Pi(a, b) => {
                if p > 0 { s.push('('); }
                if self.dep(b, 0) { let n = format!("v{}", cx.len()); let _ = write!(s, "∀ {} : ", n); self.pr(a, cx, s, 1, d - 1); s.push_str(", "); cx.push(n); self.pr(b, cx, s, 0, d - 1); cx.pop(); }
                else { self.pr(a, cx, s, 1, d - 1); s.push_str(" → "); cx.push("_".into()); self.pr(b, cx, s, 0, d - 1); cx.pop(); }
                if p > 0 { s.push(')'); }
            }
        }
    }
    fn dep(&self, t: T, i: u32) -> bool {
        if self.lb[t as usize] <= i { return false; }
        match self.at(t) { Var(j) => j == i, App(a, b) => self.dep(a, i) || self.dep(b, i), Lam(a, b) | Pi(a, b) => self.dep(a, i) || self.dep(b, i + 1), _ => false }
    }
}
fn reach(ck: &Ck, root: u32) -> BTreeSet<u32> {   // 从一个常量出发用到的全部常量
    let mut out = BTreeSet::new(); let mut st = vec![root];
    while let Some(c) = st.pop() {
        if !out.insert(c) { continue; }
        let ts: Vec<T> = match &ck.info[c as usize] {
            Info::Undef => vec![], Info::Ax { ty } => vec![*ty], Info::Def { ty, val, .. } | Info::Thm { ty, val } => vec![*ty, *val],
            Info::Ind { ty, ctors, .. } => { st.extend(ctors); vec![*ty] } Info::Ctor { ty, ind, .. } => { st.push(*ind); vec![*ty] }
            Info::Rec { ty, ind, .. } => { st.push(*ind); vec![*ty] } };
        let mut seen = HashSet::new(); let mut q = ts;
        while let Some(u) = q.pop() { if !seen.insert(u) { continue; }
            match ck.at(u) { Const(k) => st.push(k), App(a, b) | Lam(a, b) | Pi(a, b) => { q.push(a); q.push(b); } _ => {} } }
    }
    out
}
fn run() -> i32 {
    let av: Vec<String> = std::env::args().skip(1).collect();
    let mut o = Opt { pi: true, thm: false, k: false, lean: false }; let mut file = String::new(); let mut show = vec![]; let mut audit = vec![]; let mut verbose = false; let mut keep = false; let mut fuel = u64::MAX;
    for a in &av { match a.as_str() { "--nopi" => o.pi = false, "--thm" => o.thm = true, "--k" => o.k = true, "--lean" => o.lean = true, "--v" => verbose = true, "--keep" => keep = true,
        _ if a.starts_with("--show=") => show.extend(a[7..].split(',').map(String::from)), _ if a.starts_with("--audit=") => audit.extend(a[8..].split(',').map(String::from)),
        _ if a.starts_with("--fuel=") => fuel = a[7..].parse().unwrap(), _ => file = a.clone() } }
    let txt = std::fs::read_to_string(&file).expect("读文件");
    let mut ck = Ck::new(o); let mut tm: Vec<T> = vec![]; let t0 = std::time::Instant::now();
    let (mut nt, mut nd, mut nx, mut ni, mut nr, mut bad) = (0, 0, 0, 0, 0, 0); let mut pi_used = vec![]; let mut slow = vec![]; let mut large_claim: BTreeMap<String, bool> = BTreeMap::new();
    for line in txt.lines() {
        let f: Vec<&str> = line.split(' ').collect(); let g = |i: usize| f[i].parse::<u32>().unwrap();
        let st0 = ck.st.clone(); let ti = std::time::Instant::now(); ck.fuel = fuel;
        let (kind, c, r) = match f[0] {
            "n" => { assert_eq!(g(1) as usize, ck.names.len()); ck.names.push(f[2..].join(" ")); ck.info.push(Info::Undef); continue }
            "v" => { let t = ck.mk(Var(g(1))); tm.push(t); continue } "s" => { let t = ck.mk(Sort(g(1))); tm.push(t); continue } "c" => { let t = ck.mk(Const(g(1))); tm.push(t); continue }
            "a" => { let t = ck.mk(App(tm[g(1) as usize], tm[g(2) as usize])); tm.push(t); continue } "l" => { let t = ck.mk(Lam(tm[g(1) as usize], tm[g(2) as usize])); tm.push(t); continue }
            "p" => { let t = ck.mk(Pi(tm[g(1) as usize], tm[g(2) as usize])); tm.push(t); continue }
            "#" => { if f.len() >= 4 && f[1] == "large" { large_claim.insert(f[2].into(), f[3] == "1"); } continue }
            "X" => { nx += 1; ("假设", g(1), ck.add_ax(g(1), tm[g(2) as usize])) }
            "D" => { nd += 1; ("定义", g(1), ck.add_def(g(1), tm[g(2) as usize], tm[g(3) as usize], false)) }
            "T" => { nt += 1; ("定理", g(1), ck.add_def(g(1), tm[g(2) as usize], tm[g(3) as usize], true)) }
            "I" => { ni += 1; let n = g(4) as usize; let cs: Vec<(u32, T)> = (0..n).map(|i| (g(5 + 2 * i), tm[g(6 + 2 * i) as usize])).collect(); ("归纳", g(1), ck.add_ind(g(1), g(2) as usize, tm[g(3) as usize], &cs)) }
            "R" => { nr += 1; ("递归子", g(1), ck.add_rec(g(1), g(2), g(3))) }
            _ => panic!("行 {}", line) };
        let el = ti.elapsed().as_secs_f64(); let nm = ck.names[c as usize].clone();
        if ck.st.pi > st0.pi { pi_used.push(nm.clone()); }
        if el > 1.0 { slow.push((nm.clone(), el)); }
        if verbose { println!("{} {} {} 比较 {} {:.3}s", if r.is_ok() { "通过" } else { "拒绝" }, kind, nm, ck.st.defeq - st0.defeq, el); }
        if let Err(e) = r {
            bad += 1; println!("拒绝 {} {}：{}", kind, nm, e);
            if keep { // 继续核对后面的声明：把它当作假设
                if let ("D" | "T", Info::Undef) = (f[0], &ck.info[c as usize]) { let ty = tm[g(2) as usize]; let val = tm[g(3) as usize];
                    ck.info[c as usize] = if f[0] == "T" { Info::Thm { ty, val } } else { let h = 1 + ck.height(val); Info::Def { ty, val, h } }; }
            }
        }
    }
    println!("{}：{}{}{}{} 定理 {} 定义 {} 假设 {} 归纳 {} 递归子 {}，拒绝 {}，用时 {:.2}s", file.rsplit('/').next().unwrap(), if o.lean { "lean 次序" } else { "朴素次序" }, if o.pi { "，证明无关性开" } else { "，证明无关性关" },
        if o.thm { "，展开定理" } else { "" }, if o.k { "，K 式归约" } else { "" }, nt, nd, nx, ni, nr, bad, t0.elapsed().as_secs_f64());
    println!("  证明无关性用在：{}", pi_used.join(" "));
    println!("  计数：证明无关性 {} K {} eta {} 展开定理 {} 比较 {}", ck.st.pi, ck.st.k, ck.st.eta, ck.st.thm, ck.st.defeq);
    if !slow.is_empty() { println!("  超过 1 秒：{}", slow.iter().map(|(n, t)| format!("{} {:.1}s", n, t)).collect::<Vec<_>>().join("，")); }
    // kernel.py 算出的消去范围与这里的判据比较；过宽也算失败
    for i in 0..ck.info.len() { if let Info::Ind { large, .. } = &ck.info[i] { if let Some(&l) = large_claim.get(&ck.names[i]) { if l && !*large { bad += 1; println!("  大消去标记过宽：{}", ck.names[i]); } } } }
    for a in &audit { let id = match ck.names.iter().position(|n| n == a) { Some(i) => i as u32, None => { bad += 1; println!("没有 {}", a); continue } };
        let rs = reach(&ck, id); let mut ax = vec![]; let mut big = vec![]; let mut inds = vec![]; let (mut a1, mut a2) = (0, 0);
        for &c in &rs { match &ck.info[c as usize] { Info::Ax { .. } => ax.push(ck.names[c as usize].clone()), Info::Undef => ax.push(format!("未声明:{}", ck.names[c as usize])), Info::Thm { .. } => a1 += 1, Info::Def { .. } => a2 += 1,
            Info::Ind { sort, np, nidx, ctors, large, .. } => inds.push(format!("{}[Sort {}，参数 {}，指标 {}，构造子 {}{}]", ck.names[c as usize], sort, np, nidx, ctors.len(), if *sort == 0 { if *large { "，可大消去" } else { "，只到 Prop" } } else { "" })),
            Info::Rec { ind, v, .. } => if let Info::Ind { sort: 0, .. } = &ck.info[*ind as usize] { if *v > 0 { big.push(format!("{}→Sort {}", ck.names[*ind as usize], v)) } }, _ => {} } }
        if !ax.is_empty() { bad += 1; }          // 审计的结论不应留下假设
        println!("  审计 {}：用到定理 {} 定义 {}；假设 {:?}；由 Prop 到更高宇宙的消去 {:?}\n    归纳类型 {}", a, a1, a2, ax, big, inds.join("；")); }
    for a in &show { if let Some(i) = ck.names.iter().position(|n| n == a) { let ty = ck.cty(i as u32).unwrap_or(0); println!("{} : {}", a, ck.show_full(ty)); if let Info::Def { val, .. } = &ck.info[i] { println!("    := {}", ck.show_full(*val)); }
        if let Info::Ind { ctors, .. } = &ck.info[i] { for &c in ctors { let ty = ck.cty(c).unwrap(); println!("    | {} : {}", ck.names[c as usize], ck.show_full(ty)); } } } else { println!("没有 {}", a) } }
    println!("RESULT: {}", if bad > 0 { "FAILED" } else { "as stated" });
    if bad > 0 { 1 } else { 0 }
}
fn main() { let h = std::thread::Builder::new().stack_size(6 << 30).spawn(run).unwrap(); std::process::exit(h.join().unwrap_or(101)); }
