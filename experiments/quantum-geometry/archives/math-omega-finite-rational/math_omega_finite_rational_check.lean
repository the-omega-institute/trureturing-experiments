set_option maxRecDepth 16000
set_option maxHeartbeats 0

namespace Cycle18

local instance : BEq Int := ⟨fun a b => decide (a = b)⟩
def atOr (fallback : α) : List α → Nat → α
  | [], _ => fallback
  | a :: _, 0 => a
  | _ :: as, i+1 => atOr fallback as i

-- Exact rational pairs. Every division in the closed checks has nonzero divisor.
structure Ratio where
  num : Int
  den : Int

local instance (n : Nat) : OfNat Ratio n := ⟨⟨Int.ofNat n, 1⟩⟩
local instance : BEq Ratio := ⟨fun a b => a.num*b.den == b.num*a.den⟩
local instance : Neg Ratio := ⟨fun a => ⟨-a.num, a.den⟩⟩
local instance : Add Ratio := ⟨fun a b => ⟨a.num*b.den+b.num*a.den, a.den*b.den⟩⟩
local instance : Sub Ratio := ⟨fun a b => a + -b⟩
local instance : Mul Ratio := ⟨fun a b => ⟨a.num*b.num, a.den*b.den⟩⟩
local instance : Div Ratio := ⟨fun a b => ⟨a.num*b.den, a.den*b.num⟩⟩

def ratioPow (a : Ratio) : Nat → Ratio
  | 0 => 1
  | n+1 => a * ratioPow a n

abbrev Point := Int × Int

def points (m : Nat) : List Point :=
  (1, 0) :: ((List.range m).flatMap fun j =>
    let q := j + 1
    ((List.range (2*m+1)).map fun i => (Int.ofNat i - Int.ofNat m, Int.ofNat q)).filter
      (fun (p, _) => Nat.gcd p.natAbs q == 1))

def sumPhi (m : Nat) : Nat :=
  ((List.range m).map fun j =>
    ((List.range (j+1)).countP fun i => Nat.gcd (i+1) (j+1) == 1)).sum

def circleNumerator (a : Point) : Point :=
  let (p, q) := a
  (q*q-p*p, 2*p*q)

def quadrant (v : Point) : Nat :=
  let (x, y) := v
  if x > 0 && y >= 0 then 0
  else if y > 0 then 1
  else if x < 0 then 2
  else 3

def circleLE (a b : Point) : Bool :=
  let c := circleNumerator a
  let d := circleNumerator b
  let i := quadrant c
  let j := quadrant d
  if i == j then c.1*d.2 - c.2*d.1 >= 0 else i < j

def insertCircle (a : Point) : List Point → List Point
  | [] => [a]
  | b :: bs => if circleLE a b then a :: b :: bs else b :: insertCircle a bs

def projectiveDet (a b : Point) : Int := b.1*a.2 - a.1*b.2
def normSq (a : Point) : Nat := (a.1*a.1 + a.2*a.2).natAbs

def fareyCheck (m : Nat) : Bool :=
  let ps := (points m).foldl (fun sorted a => insertCircle a sorted) []
  let next := ps.drop 1 ++ ps.take 1
  let pairs := ps.zip next
  let denominators := pairs.map fun (a, b) => normSq a * normSq b
  -- After testing unit determinants the squared gaps are 4 divided by these denominators.
  let d := m*m+1
  ps.length == 4*sumPhi m &&
    pairs.all (fun (a, b) => (projectiveDet a b).natAbs == 1) &&
    denominators.all (fun x => d <= x) &&
    denominators.countP (fun x => x == d) == 4

abbrev Vec := Ratio × Ratio × Ratio
abbrev Mat := List (List Ratio)

def dot (a b : Vec) : Ratio :=
  let (x, y, z) := a
  let (p, q, r) := b
  x*p+y*q+z*r

def cross (a b : Vec) : Vec :=
  let (x, y, z) := a
  let (p, q, r) := b
  (y*r-z*q, z*p-x*r, x*q-y*p)

def add (a b : Vec) : Vec :=
  let (x, y, z) := a
  let (p, q, r) := b
  (x+p, y+q, z+r)

def scale (s : Ratio) (a : Vec) : Vec :=
  let (x, y, z) := a
  (s*x, s*y, s*z)

def identity3 : Mat := [[1,0,0], [0,1,0], [0,0,1]]

def outer (a : Vec) : Mat :=
  let (x, y, z) := a
  [[x*x,x*y,x*z], [y*x,y*y,y*z], [z*x,z*y,z*z]]

def skew (a : Vec) : Mat :=
  let (x, y, z) := a
  [[0,-z,y], [z,0,-x], [-y,x,0]]

def matScale (s : Ratio) (a : Mat) : Mat := a.map (List.map (s * ·))
def matAdd (a b : Mat) : Mat := List.zipWith (List.zipWith (· + ·)) a b

def matMul3 (a b : Mat) : Mat :=
  a.map fun row => (List.range 3).map fun j =>
    (List.zipWith (fun x bRow => x * atOr 0 bRow j) row b).sum

def rotation (a : Vec) : Mat :=
  let u := dot a a
  matScale (1/(1+u))
    (matAdd (matAdd (matScale (1-u) identity3) (matScale 2 (skew a))) (matScale 2 (outer a)))

def composition (a b : Vec) : Bool :=
  let d := 1 - dot a b
  let product := matMul3 (rotation a) (rotation b)
  d != 0 &&
    product == rotation (scale (1/d) (add (add a b) (cross a b))) &&
    product != rotation (scale (1/d) (add (add a b) (cross b a))) &&
    product != matMul3 (rotation b) (rotation a)

def halfTurn (a : Vec) : Bool :=
  let u := dot a a
  u != 0 &&
    matMul3 (rotation a) (rotation (scale (1/u) a)) ==
      matAdd (matScale (2/u) (outer a)) (matScale (-1) identity3)

def factorial (n : Nat) : Nat := ((List.range n).map Nat.succ).prod

def taylorHalf (k : Nat) : Ratio :=
  let real := ((List.range (k/2+1)).map fun j =>
    ratioPow (-1/2) j / ⟨Int.ofNat (factorial (2*j)), 1⟩).sum
  let imaginary := ((List.range ((k+1)/2)).map fun j =>
    ratioPow (-1/2) j / ⟨Int.ofNat (factorial (2*j+1)), 1⟩).sum
  real*real + (1/2)*imaginary*imaginary

def jets : List Int :=
  (List.range 7).foldl (fun ps m => ps ++ [-2*atOr 0 ps (m+1) - 2*atOr 0 ps m]) [1, -2]

def jetCheck : Bool :=
  let numerators := jets.zipIdx |>.map (fun (p, m) => p * (2 : Int)^(8-m))
  let linear := 0 :: numerators
  let quadratic := 0 :: linear
  let product := (numerators.zipIdx).map fun (c, m) =>
    2*c + 2*atOr 0 linear m + atOr 0 quadratic m
  jets == [1,-2,2,0,-4,8,-8,0,16] && product == [512,0,0,0,0,0,0,0,0]

def kappa (x : Ratio) : Ratio := 1/(1+x*x)
def secantError (x h : Ratio) : Ratio :=
  (kappa (x+h)-kappa x)/h + 2*x/((1+x*x)*(1+x*x))

def secantCheck (x h expected : Ratio) : Bool :=
  h != 0 && secantError x h == expected &&
    h*(3*x*x+2*x*h-1)/((1+x*x)*(1+x*x)*(1+(x+h)*(x+h))) == expected

abbrev Simplex := List Nat

def simplices (n : Nat) : Nat → List Simplex
  | 0 => [[]]
  | k+1 => (simplices n k).flatMap fun face =>
    ((List.range n).filter (fun j => face.all (· < j))).map (fun j => face ++ [j])

def derivative (f : Simplex → Int) (s : Simplex) : Int :=
  ((List.range s.length).map fun j => (-1 : Int)^j * f (s.eraseIdx j)).sum

def cone (f : Simplex → Int) (s : Simplex) : Int :=
  if s.headD 0 == 0 then 0 else f (0 :: s)

def basis (a b : Simplex) : Int := if a == b then 1 else 0

def simplicialCheck (n : Nat) : Bool :=
  let edges := simplices n 2
  let triangles := simplices n 3
  let tetrahedra := simplices n 4
  -- Evaluating on all basis elements checks every matrix entry.
  edges.all (fun edge => tetrahedra.all (fun tet => derivative (derivative (basis edge)) tet == 0)) &&
  triangles.all (fun a => triangles.all (fun b =>
    derivative (cone (basis a)) b + cone (derivative (basis a)) b == basis a b))


theorem _root_.cycle18_math_omega_finite_rational_check :
    ((List.range 12).all (fun k => Cycle18.fareyCheck (k+1)) &&
     Cycle18.composition (1/2,0,0) (0,1/3,0) &&
     Cycle18.composition (1/3,1/2,0) (1/4,0,-1/2) &&
     Cycle18.composition (2,0,0) (1,1/3,-1/4) &&
     [(1,0,0),(1,1,0),(1,2,2),(1,2,0)].all Cycle18.halfTurn &&
     ([1,2,3,4].map Cycle18.taylorHalf == [3/2,17/16,283/288,9201/9216]) &&
     Cycle18.jetCheck &&
     Cycle18.secantCheck 1 (1/4) (5/82) &&
     Cycle18.secantCheck (1/2) (1/4) 0 &&
     Cycle18.secantCheck (1/3) 1 0 &&
     Cycle18.secantCheck (1/4) (13/8) 0 &&
     Cycle18.secantCheck (2/5) (13/20) 0 &&
     [4,5].all Cycle18.simplicialCheck) = true := by
  decide +kernel

#print axioms cycle18_math_omega_finite_rational_check

end Cycle18
