set_option maxRecDepth 12000
set_option maxHeartbeats 0

structure QRat where
  num : Int
  den : Nat
  deriving DecidableEq

namespace QRat

def reduced (num den : Int) : QRat :=
  if num = 0 ∨ den = 0 then ⟨0, 1⟩
  else
    let g := Nat.gcd num.natAbs den.natAbs
    ⟨(if den < 0 then -num else num) / (g : Int), den.natAbs / g⟩

instance : OfNat QRat n := ⟨⟨n, 1⟩⟩
instance : Inhabited QRat := ⟨0⟩
instance : Neg QRat := ⟨fun a => ⟨-a.num, a.den⟩⟩
instance : Add QRat :=
  ⟨fun a b => reduced (a.num * b.den + b.num * a.den) ((a.den : Int) * b.den)⟩
instance : Sub QRat := ⟨fun a b => a + (-b)⟩
instance : Mul QRat := ⟨fun a b => reduced (a.num * b.num) ((a.den : Int) * b.den)⟩

def lt (a b : QRat) : Bool := decide (a.num * b.den < b.num * a.den)

end QRat

structure ProjTernion where
  w : Int
  x : Int
  y : Int
  z : Int
  deriving DecidableEq, Inhabited

namespace ProjTernion

def one : ProjTernion := ⟨1, 0, 0, 0⟩
def i : ProjTernion := ⟨0, 1, 0, 0⟩
def j : ProjTernion := ⟨0, 0, 1, 0⟩
def k : ProjTernion := ⟨0, 0, 0, 1⟩

def dot (a b : ProjTernion) : Int := a.w*b.w + a.x*b.x + a.y*b.y + a.z*b.z
def sqNorm (a : ProjTernion) : Int := dot a a
def gcd (a : ProjTernion) : Nat := Nat.gcd (Nat.gcd a.w.natAbs a.x.natAbs)
  (Nat.gcd a.y.natAbs a.z.natAbs)
def scale (d : Int) (a : ProjTernion) : ProjTernion :=
  ⟨d*a.w, d*a.x, d*a.y, d*a.z⟩
def divide (a : ProjTernion) (d : Int) : ProjTernion := ⟨a.w/d, a.x/d, a.y/d, a.z/d⟩
def conj (a : ProjTernion) : ProjTernion := ⟨a.w, -a.x, -a.y, -a.z⟩
def mul (a b : ProjTernion) : ProjTernion :=
  ⟨a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z, a.w*b.x+a.x*b.w+a.y*b.z-a.z*b.y,
   a.w*b.y-a.x*b.z+a.y*b.w+a.z*b.x, a.w*b.z+a.x*b.y-a.y*b.x+a.z*b.w⟩
def kappa (a b : ProjTernion) : QRat := QRat.reduced ((dot a b)^2) (sqNorm a * sqNorm b)

end ProjTernion

structure PythSpinor where
  p : ProjTernion
  radius : Nat
  deriving DecidableEq, Inhabited

namespace PythSpinor

def valid (a : PythSpinor) : Bool :=
  decide (a.radius > 0 ∧ a.p.sqNorm = (a.radius : Int)^2 ∧ Nat.gcd a.p.gcd a.radius = 1)
def reduce (p : ProjTernion) (r : Nat) : PythSpinor :=
  let d := Nat.gcd p.gcd r
  ⟨p.divide d, r / d⟩
def lift (u : ProjTernion) : PythSpinor :=
  let s := u.x^2 + u.y^2 + u.z^2
  reduce ⟨u.w^2-s, 2*u.w*u.x, 2*u.w*u.y, 2*u.w*u.z⟩ (u.w^2+s).toNat
def mul (a b : PythSpinor) : PythSpinor := reduce (a.p.mul b.p) (a.radius*b.radius)
def conjugate (a : PythSpinor) : PythSpinor := ⟨a.p.conj, a.radius⟩
def heap (a b c : PythSpinor) : PythSpinor := (a.mul b.conjugate).mul c
def kappa (a b : PythSpinor) : QRat :=
  let r : Int := (a.radius : Int) * b.radius
  QRat.reduced (r + a.p.dot b.p) (2*r)

end PythSpinor

-- Fraction-free elimination on these matrices. Their leading pivots are nonzero
-- up to the last step. Every intermediate integer division is checked.
def bareissRow (pivot prev : Int) (top row : List Int) : Option (List Int) :=
  match top, row with
  | _, [] => none
  | _, col :: tail =>
    (top.zip tail).mapM fun (t,v) =>
      let n := pivot*v - col*t
      if n % prev = 0 then some (n / prev) else none

def bareissAux (prev : Int) (rows : List (List Int)) : Nat → Option Int
  | 0 => some 1
  | 1 => (rows.head?).bind List.head?
  | k+2 =>
    match rows with
    | [] => none
    | row :: tail =>
      match row with
      | [] => none
      | pivot :: top =>
        if pivot = 0 then none
        else (tail.mapM (bareissRow pivot prev top)).bind (fun next => bareissAux pivot next (k+1))

def gramDet {α : Type} (points : List α) (entry : α → α → Int) (den : Int) : Option QRat :=
  (bareissAux 1 (points.map fun a => points.map (entry a)) points.length).map
    (fun d => QRat.reduced d den)

def spinCheck : Bool :=
  let e : PythSpinor := ⟨ProjTernion.one, 1⟩
  let g : PythSpinor := ⟨⟨1,1,1,1⟩, 2⟩
  let orbit := ((List.range 6).foldl (fun (a, xs) _ =>
    let next := a.mul g
    (next, next :: xs)) (e, [])).2.reverse
  let expected : List PythSpinor :=
    [g, ⟨⟨-1,1,1,1⟩,2⟩, ⟨⟨-1,0,0,0⟩,1⟩, ⟨⟨-1,-1,-1,-1⟩,2⟩, ⟨⟨1,-1,-1,-1⟩,2⟩, e]
  let spin := ([⟨1,0,0,0⟩, ⟨1,1,0,0⟩, ⟨1,0,1,0⟩, ⟨1,0,0,1⟩, ⟨3,1,1,1⟩, ⟨1,1,1,1⟩] :
    List ProjTernion).map PythSpinor.lift
  let rays : List ProjTernion :=
    [⟨1,0,0,0⟩, ⟨0,1,0,0⟩, ⟨0,0,1,0⟩, ⟨0,0,0,1⟩, ⟨1,1,0,0⟩, ⟨1,0,1,0⟩,
      ⟨1,0,0,1⟩, ⟨0,1,1,0⟩, ⟨0,1,0,1⟩, ⟨0,0,1,1⟩, ⟨1,1,1,1⟩]
  let detSpin := fun (points : List PythSpinor) =>
    let den := points.foldl (fun acc p => acc * (2 * (p.radius : Int)^2)) 1
    gramDet points (fun a b => (a.radius : Int) * b.radius + a.p.dot b.p) den
  let detProj := fun (points : List ProjTernion) =>
    let den := points.foldl (fun acc p => acc * p.sqNorm^2) 1
    gramDet points (fun a b => (a.dot b)^2) den
  spin.all PythSpinor.valid && orbit.all PythSpinor.valid &&
  decide (orbit = expected) &&
  decide (orbit.map (fun a => a.kappa e) = [QRat.reduced 3 4, QRat.reduced 1 4, 0,
    QRat.reduced 1 4, QRat.reduced 3 4, 1]) &&
  spin.all (fun a => spin.all (fun b =>
    let t := (2 : QRat) * a.kappa b - 1
    (a.mul b).valid && decide (a.p.kappa b.p = t*t) &&
    spin.all (fun c => (a.heap b c).valid))) &&
  decide (detSpin (spin.take 5) = some (QRat.reduced 1 32)) &&
  decide (detSpin spin = some 0) &&
  decide (detProj (rays.take 10) = some (QRat.reduced 1 64)) &&
  decide (detProj rays = some 0)

structure Quad where
  a : QRat
  b : QRat
  deriving DecidableEq

namespace Quad

def scalar (a : QRat) : Quad := ⟨a,0⟩
def add (x y : Quad) : Quad := ⟨x.a+y.a,x.b+y.b⟩
def sub (x y : Quad) : Quad := ⟨x.a-y.a,x.b-y.b⟩
def mul (linear constant : QRat) (x y : Quad) : Quad :=
  ⟨x.a*y.a+constant*x.b*y.b, x.a*y.b+x.b*y.a+linear*x.b*y.b⟩

def chebyshev (x : Quad) (n : Nat) : Quad :=
  let step := fun (a,b) _ => (b, (mul 1 1 (mul 1 1 (scalar 2) x) b).sub a)
  ((List.range n).foldl step (scalar 1, x)).1

end Quad

def extensionCheck : Bool :=
  let d : Quad := ⟨0,1⟩
  let m := Quad.mul 0 2
  let half : Quad := ⟨0,QRat.reduced 1 2⟩
  let complexMul := fun (a,b) (c,d) => ((m a c).sub (m b d), (m a d).add (m b c))
  let u := (half,half)
  let u2 := complexMul u u
  let u4 := complexMul u2 u2
  let u8 := complexMul u4 u4
  let f : Quad := ⟨0,1⟩
  let golden := (List.range 12).foldl (fun (v,a,b,sign,ok) _ =>
    let w := Quad.mul 1 1 v f
    let bar : Quad := ⟨w.a+w.b,-w.b⟩
    let expected : Quad := ⟨a,b⟩
    (w,b,a+b,-sign,ok && decide (w = expected ∧ Quad.mul 1 1 w bar = Quad.scalar sign)))
    (Quad.scalar 1, (0 : QRat), (1 : QRat), (-1 : QRat), true)
  let h : Quad := ⟨0,QRat.reduced 1 2⟩
  let h2 : Quad := ⟨QRat.reduced (-1) 2,QRat.reduced 1 2⟩
  decide ((m half half).add (m half half) = Quad.scalar 1) &&
  decide (u2 = (Quad.scalar 0, Quad.scalar 1)) &&
  decide (u4 = (Quad.scalar (-1), Quad.scalar 0)) &&
  decide (u8 = (Quad.scalar 1, Quad.scalar 0)) &&
  decide (m (d.add d) (d.add d) = Quad.scalar 8) &&
  golden.2.2.2.2 &&
  decide (h.chebyshev 5 = Quad.scalar (-1) ∧ h.chebyshev 10 = Quad.scalar 1 ∧
    h2.chebyshev 5 = Quad.scalar 1)

def lpsCheck : Bool :=
  let gs : List ProjTernion :=
    [⟨1,2,0,0⟩,⟨1,-2,0,0⟩,⟨1,0,2,0⟩,⟨1,0,-2,0⟩,⟨1,0,0,2⟩,⟨1,0,0,-2⟩]
  let axes := [ProjTernion.i, ProjTernion.j, ProjTernion.k]
  let mu := QRat.reduced (-1) 15
  gs.all (fun g => decide (g.sqNorm = 5 ∧ g.mul g.conj = ⟨5,0,0,0⟩) &&
    gs.any (fun h => decide (h = g.conj))) &&
  decide (gs.foldl (fun n g => if 0 < g.x+g.y+g.z then n+1 else n) (0 : Nat) = 3) &&
  axes.all (fun e => axes.all (fun f =>
    let total := gs.foldl (fun s g => s + ((g.mul e).mul g.conj).dot f) 0
    decide (QRat.reduced total 30 = if e = f then mu else 0))) &&
  QRat.lt (9*mu*mu) 5

structure Jet8Rat where
  coefficients : List QRat
  deriving DecidableEq

namespace Jet8Rat

def tabulate (f : Nat → QRat) : Jet8Rat := ⟨(List.range 9).map f⟩
def coefficientAt : List QRat → Nat → QRat
  | [], _ => 0
  | c :: _, 0 => c
  | _ :: cs, i+1 => coefficientAt cs i
def coeff (a : Jet8Rat) (i : Nat) : QRat := coefficientAt a.coefficients i
def const (c : QRat) : Jet8Rat := tabulate (fun i => if i = 0 then c else 0)
def add (a b : Jet8Rat) : Jet8Rat := tabulate (fun i => a.coeff i + b.coeff i)
def mul (a b : Jet8Rat) : Jet8Rat := tabulate fun n =>
  (List.range (n+1)).foldl (fun s i => s + a.coeff i * b.coeff (n-i)) 0
def scale (a : Jet8Rat) (c : QRat) : Jet8Rat := tabulate (fun i => a.coeff i*c)
def compose (a b : Jet8Rat) : Jet8Rat :=
  a.coefficients.foldr (fun c v => (v.mul b).add (const c)) (const 0)

def sign (n : Nat) : Int := if n % 2 = 0 then 1 else -1
def factorial (n : Nat) : Nat := (List.range n).foldl (fun acc k => acc * (k+1)) 1
def expJet (negative : Bool) : Jet8Rat :=
  tabulate fun i => QRat.reduced (if negative then sign i else 1) (factorial i)
def cosJet : Jet8Rat :=
  tabulate fun i => if i % 2 == 0 then QRat.reduced (sign (i/2)) (factorial i) else 0
def sinJet : Jet8Rat :=
  tabulate fun i => if i % 2 == 1 then QRat.reduced (sign (i/2)) (factorial i) else 0
def atanJet : Jet8Rat :=
  tabulate fun i => if i % 2 == 1 then QRat.reduced (sign (i/2)) i else 0

end Jet8Rat

def jetCheck : Bool :=
  let one := Jet8Rat.const 1
  let eta := Jet8Rat.tabulate (fun i => if i = 1 then 1 else 0)
  let etaSquared := eta.mul eta
  let recip := Jet8Rat.tabulate (fun i =>
    if i % 2 == 0 then QRat.reduced (Jet8Rat.sign (i/2)) 1 else 0)
  let angle := Jet8Rat.atanJet.scale 2
  let divide := fun (a b : QRat) => QRat.reduced (a.num * b.den) ((a.den : Int) * b.num)
  let tangentDouble := fun (x : QRat) => divide (2*x) (1-x*x)
  let t2 := tangentDouble (QRat.reduced 1 5)
  let t4 := tangentDouble t2
  let x := QRat.reduced 1 239
  decide ((Jet8Rat.expJet false).mul (Jet8Rat.expJet true) = one) &&
  decide ((Jet8Rat.cosJet.mul Jet8Rat.cosJet).add (Jet8Rat.sinJet.mul Jet8Rat.sinJet) = one) &&
  decide ((one.add etaSquared).mul recip = one) &&
  decide (Jet8Rat.cosJet.compose angle = (one.add (etaSquared.scale (-1))).mul recip) &&
  decide (Jet8Rat.sinJet.compose angle = (eta.scale 2).mul recip) &&
  decide (t2 = QRat.reduced 5 12 ∧ t4 = QRat.reduced 120 119 ∧ divide (t4-x) (1+t4*x) = 1)

theorem cycle16_omega_math_extensions_check :
    (spinCheck && extensionCheck && lpsCheck && jetCheck) = true := by decide +kernel

#print axioms cycle16_omega_math_extensions_check
